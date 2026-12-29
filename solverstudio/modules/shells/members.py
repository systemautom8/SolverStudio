"""Beams from the solid members of a frame (a weldment): every picked body that is a straight bar of constant section
becomes a beam along its axis.

    python -m solverstudio.modules.shells.members job.json out.npz      (child process: gmsh)

For each body: the axis is the principal axis of least inertia through the centroid; the section is the body cut at
mid-length (gmsh OCC intersect), meshed and measured by section.properties (A, principal second moments, Saint-Venant
J); the beam's length is V / A, centred on the centroid (a mitred end - SOLIDWORKS' default corner treatment - makes
the extreme vertices a section depth too far apart). A body whose inertia about its axis differs from (Iy + Iz) V / A
by more than 3 % is refused (not a straight member of constant section).

Joints: two members whose axes pass within 0.6 x the larger section size of each other meet there (the usual "members
meet at their axes" weldment model); contacts that share a member position are ONE joint with one node (three members
at a corner, two members ending on the same spot of a through member).
Fixtures / loads are face picks: an END face (normal along the axis) acts on the member's end node, a SIDE face on the
member's nodes along the face's own extent; a load is shared by the faces' areas and, along a member, by the nodes'
tributary lengths; a pressure acts with the face's integrated area vector (zero on a whole round bar).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import numpy as np

from .cad import DOFS


def _seg_closest(p0, p1, q0, q1):
    """Closest points of segments p0-p1 and q0-q1 -> (s, t, distance), s, t in [0, 1]."""
    d1, d2, r = p1 - p0, q1 - q0, p0 - q0
    a, e, f = d1 @ d1, d2 @ d2, d2 @ r
    c, b = d1 @ r, d1 @ d2
    den = a * e - b * b
    s = np.clip((b * f - c * e) / den, 0, 1) if den > 1e-12 * a * e else 0.0
    t = (b * s + f) / e
    if t < 0:
        t, s = 0.0, np.clip(-c / a, 0, 1)
    elif t > 1:
        t, s = 1.0, np.clip((b - c) / a, 0, 1)
    return float(s), float(t), float(np.linalg.norm((p0 + s * d1) - (q0 + t * d2)))


def _half_depth(mm, axis):
    """Half of what member mm's section covers along the unit vector axis (its bounding rectangle in the section)."""
    return abs(float(mm["y"] @ axis)) * mm["half"][0] + abs(float(mm["z"] @ axis)) * mm["half"][1]


def recognise(sp, b, h, tol=0.005):
    """A standard profile matching the measured section within 0.5 % on A and both second moments -> its CalculiX
    description {"shape": rect | circ | pipe | box, ...} (b = width along y, h = height along z), else None."""
    from .model import section_props
    I_hi, I_lo = max(sp["Iyy"], sp["Izz"]), min(sp["Iyy"], sp["Izz"])     # principal values are what matter
    I_hi, I_lo = sp["I1"], sp["I2"]
    cands = [{"shape": "rect", "b": b, "h": h}, {"shape": "circ", "d": max(b, h)}]
    R = sp["c_max"]
    if sp["A"] < np.pi * R ** 2 * 0.98:
        ri2 = R ** 2 - sp["A"] / np.pi
        if ri2 > 0:
            cands.append({"shape": "pipe", "D": 2 * R, "t": R - np.sqrt(ri2)})
    # box of uniform wall: A = b h - (b - 2t)(h - 2t)  ->  4 t^2 - 2 (b + h) t + A = 0
    disc = (2 * (b + h)) ** 2 - 16 * sp["A"]
    if disc > 0:
        t = (2 * (b + h) - np.sqrt(disc)) / 8
        if 0 < t < min(b, h) / 2:
            cands.append({"shape": "box", "b": b, "h": h, "t": t})
    for c in cands:
        q = section_props(c)
        Ic = sorted((q["Iy"], q["Iz"]), reverse=True)
        if (abs(q["A"] / sp["A"] - 1) < tol and abs(Ic[0] / I_hi - 1) < tol and abs(Ic[1] / I_lo - 1) < tol):
            return c
    return None


def _face_samples(gmsh, f, n=32):
    """Midpoint samples over face f's parameter box, kept where they lie on the (trimmed) face -> points (k, 3) and
    area vectors (k, 3) on one consistent side of the face, scaled so that their lengths sum to the face's area."""
    mn, mx = gmsh.model.getParametrizationBounds(2, int(f))
    du, dv = (mx[0] - mn[0]) / n, (mx[1] - mn[1]) / n
    U, V = np.meshgrid(mn[0] + (np.arange(n) + 0.5) * du, mn[1] + (np.arange(n) + 0.5) * dv)
    uv = np.c_[U.ravel(), V.ravel()]
    keep = np.array([gmsh.model.isInside(2, int(f), [float(a), float(b)], parametric=True) > 0 for a, b in uv])
    if not keep.any():
        raise SystemExit(f"Face {f}: could not sample it")
    uv = uv[keep]
    X = np.asarray(gmsh.model.getValue(2, int(f), uv.ravel().tolist())).reshape(-1, 3)
    D = np.asarray(gmsh.model.getDerivative(2, int(f), uv.ravel().tolist())).reshape(-1, 6)
    dA = np.cross(D[:, :3], D[:, 3:]) * du * dv
    a = np.linalg.norm(dA, axis=1).sum()
    return X, dA * (gmsh.model.occ.getMass(2, int(f)) / a if a > 0 else 1.0)


def _face_edge_points(gmsh, f, n=16):
    """Points along face f's boundary edges (their ends included) - where the face ends, unlike interior samples."""
    out = []
    for _d, cv in gmsh.model.getBoundary([(2, int(f))], combined=False, oriented=False):
        mn, mx = gmsh.model.getParametrizationBounds(1, abs(int(cv)))
        ts = np.linspace(mn[0], mx[0], n)
        out.append(np.asarray(gmsh.model.getValue(1, abs(int(cv)), ts.tolist())).reshape(-1, 3))
    return np.concatenate(out) if out else np.zeros((0, 3))


def _section_of(gmsh, geometry, v, c, axis, R, h):
    """Cut body v at its centroid normal to the axis in a fresh model -> (points (n, 3), tris)."""
    from ...core.mesher import _build
    cur = gmsh.model.getCurrent()
    gmsh.model.add(f"sec{v}")
    _build(gmsh, geometry)
    occ = gmsh.model.occ
    occ.synchronize()
    x = np.cross(axis, [1, 0, 0] if abs(axis[0]) < 0.9 else [0, 1, 0])
    x /= np.linalg.norm(x)
    disk = occ.addDisk(*c, R, R, zAxis=list(axis), xAxis=list(x))
    out, _ = occ.intersect([(3, v)], [(2, disk)], removeObject=True, removeTool=True)
    keep = {tg for d, tg in out if d == 2}
    occ.remove([e for e in occ.getEntities(3)], recursive=True)
    occ.synchronize()
    for d, tg in gmsh.model.getEntities(2):
        if tg not in keep:
            gmsh.model.removeEntities([(d, tg)], recursive=False)
    gmsh.option.setNumber("Mesh.MeshSizeMax", h)
    gmsh.option.setNumber("Mesh.MeshSizeMin", h / 4)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 24)
    gmsh.model.mesh.generate(2)
    tags, X, _ = gmsh.model.mesh.getNodes()
    pos = {int(t): i for i, t in enumerate(tags)}
    tris = []
    for s in keep:
        ets, _e, en = gmsh.model.mesh.getElements(2, s)
        for ty, e in zip(ets, en):
            if int(ty) == 2:
                tris.append(np.array([pos[int(i)] for i in e], int).reshape(-1, 3))
    gmsh.model.remove()
    gmsh.model.setCurrent(cur)
    if not tris:
        raise SystemExit(f"Body {v}: the cut through its middle gave no section")
    return np.asarray(X).reshape(-1, 3), np.concatenate(tris)


def _child(job_path, out_path):
    import gmsh
    from ...core.mesher import _build
    from .section import properties
    with open(job_path, encoding="utf-8") as fh:
        job = json.load(fh)
    gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
    gmsh.model.add("frame")
    _build(gmsh, job["geometry"])
    occ = gmsh.model.occ
    occ.synchronize()
    vols = [tg for _d, tg in gmsh.model.getEntities(3)]
    bodies = [int(b) for b in (job.get("bodies") or vols)]
    mem = []
    for v in bodies:
        V = occ.getMass(3, v)
        c = np.array(occ.getCenterOfMass(3, v))
        I = np.array(occ.getMatrixOfInertia(3, v)).reshape(3, 3)
        w, U = np.linalg.eigh(I)
        axis = U[:, 0] / np.linalg.norm(U[:, 0])                 # least inertia: along the member
        pts = gmsh.model.getBoundary([(3, v)], combined=False, oriented=False, recursive=True)
        X = np.array([gmsh.model.getValue(0, tg, []) for d, tg in pts if d == 0])
        s = (X - c) @ axis
        L = float(s.max() - s.min())
        rad = float(np.max(np.linalg.norm((X - c) - np.outer((X - c) @ axis, axis), axis=1)))
        Ps, Ts = _section_of(gmsh, job["geometry"], v, c, axis, 3 * rad, max(rad / 12, 1e-3))
        e1 = np.cross(axis, [1, 0, 0] if abs(axis[0]) < 0.9 else [0, 1, 0])
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(axis, e1)
        yz = np.c_[(Ps - c) @ e1, (Ps - c) @ e2]
        used = np.unique(Ts)
        rem = -np.ones(len(yz), int)
        rem[used] = np.arange(len(used))
        sp = properties(yz[used], rem[Ts])
        # the beam's length is V / A: the extreme vertices of a mitred member lie a section depth beyond its corners
        # and A x (vertex extent) / V = 1.087 refused a mitred 40 x 40 x 500 tube (review 2026-12-24). Constant
        # section: the body's inertia about its own axis must be (Iy + Iz) x V / A (exact for mitred ends too).
        # A square-ended member keeps its exact vertex extent (the meshed section of a round bar is ~1 % small, so
        # V / A would lengthen it by that much); only evidently cut ends (mitres) take V / A.
        L_ext = L
        mitred = abs(sp["A"] * L_ext / V - 1) > 0.02
        L = V / sp["A"] if mitred else L_ext
        polar = w[0] / ((sp["Iyy"] + sp["Izz"]) * L)
        if abs(polar - 1) > 0.04 or L > 1.02 * L_ext or L < L_ext - 5 * rad:
            raise SystemExit(f"Body {v}: not a straight member of constant section (its inertia about its axis is "
                             f"{(polar - 1) * 100:+.1f} % off that of its mid-length section) - model it as a solid or "
                             "a shell")
        # principal axes of the section: the width direction y = the axis of the larger second moment
        S = np.array([[sp["Izz"], sp["Iyz"]], [sp["Iyz"], sp["Iyy"]]])     # int [y^2, yz; yz, z^2]
        lam, Q = np.linalg.eigh(S)
        ya = Q[:, 1]                                       # direction with the larger int (.)^2: the section's width
        ydir = ya[0] * e1 + ya[1] * e2
        Iz, Iy = float(lam[1]), float(lam[0])              # Iz = int y^2 (bending about z), Iy = int z^2
        cen = c + sp["cy"] * e1 + sp["cz"] * e2
        yy = (Ps[used] - cen) @ ydir
        zz = (Ps[used] - cen) @ np.cross(axis, ydir)
        shape = recognise(sp, float(np.ptp(yy)), float(np.ptp(zz)))
        if mitred:                                         # centred on the centroid
            p0 = cen - axis * (L / 2 + float((cen - c) @ axis))
            p1 = cen + axis * (L / 2 - float((cen - c) @ axis))
        else:                                              # the extreme vertices
            p0 = cen + axis * float(s.min() - (cen - c) @ axis)
            p1 = cen + axis * float(s.max() - (cen - c) @ axis)
        # extreme fibres in the principal frame (for the beam stress at the display nodes)
        zdir = np.cross(axis, ydir)
        mem.append({"body": v, "p0": p0, "p1": p1, "L": L, "axis": axis, "y": ydir, "z": zdir, "cen": cen,
                    "section": {"shape": "general", "A": sp["A"], "Iy": Iy, "Iz": Iz, "J": sp["J"],
                                **({"as": shape} if shape else {})},
                    "size": 2 * rad, "c_max": sp["c_max"], "volume": V,
                    "half": (0.5 * float(np.ptp(yy)), 0.5 * float(np.ptp(zz)))})
    # joints between members: pairwise contacts first ...
    nm = len(mem)
    cuts = [[0.0, 1.0] for _ in range(nm)]
    raw = []                                               # (i, s_i, j, s_j, point, a through member takes part)
    for i in range(nm):
        for j in range(i + 1, nm):
            a, b = mem[i], mem[j]
            si, sj, d = _seg_closest(a["p0"], a["p1"], b["p0"], b["p1"])
            if d <= 0.6 * max(a["size"], b["size"]):
                pa = a["p0"] + si * (a["p1"] - a["p0"])
                pb = b["p0"] + sj * (b["p1"] - b["p0"])
                end_a, end_b = min(si, 1 - si) < 1e-6, min(sj, 1 - sj) < 1e-6
                # a member ending on another one's side: the joint is on the THROUGH member's axis (it stays
                # straight, the ending member is extended / trimmed to it); two ends meeting: halfway
                pt = pb if end_a and not end_b else pa if end_b and not end_a else 0.5 * (pa + pb)
                if end_a and not end_b:
                    si = None
                if end_b and not end_a:
                    sj = None
                # an ending member keeps its end parameter but its end node moves to the joint point
                si = si if si is not None else float(np.round(_seg_closest(a["p0"], a["p1"], pt, pt + 1e-9)[0]))
                sj = sj if sj is not None else float(np.round(_seg_closest(b["p0"], b["p1"], pt, pt + 1e-9)[0]))
                raw.append((i, si, j, sj, pt, not (end_a and end_b)))
    # ... then ONE joint per place. Made pairwise, three members at a corner got three nodes and the third member shared
    # none (review 2026-12-24): contacts at the same end of a member are one place. Along a member that runs through, two
    # contacts are one place only when the members that end there lie over each other, the middle of one within the
    # other's half depth along the shared member, and never through a chain of neighbours. (Half the size of the SHARED
    # member was taken, link by link: ten 40 mm slats at 60 mm pitch on two 100 mm rails became 2 joints instead of 20,
    # the deflection 17.2 % too small in Kratos while Elmer stopped - review 2026-12-25)
    parent = list(range(len(raw)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    at = {}                                                # member -> [(parameter, half depth along it, contact)]
    for a, (i, si, j, sj, _pt, _thr) in enumerate(raw):
        for m_, s_, o_ in ((i, si, j), (j, sj, i)):
            at.setdefault(m_, []).append((s_, _half_depth(mem[o_], mem[m_]["axis"]) / max(mem[m_]["L"], 1e-12), a))
    for ends in at.values():
        ends.sort()
        first = None                                       # the contact that opened the place
        for s_, hw, a in ends:
            one = first is not None and (s_ - first[0] <= 1e-9 or
                                         (1e-6 < s_ < 1 - 1e-6 and 1e-6 < first[0] and s_ - first[0] < min(hw, first[1])))
            if one:
                parent[find(a)] = find(first[2])
            else:
                first = (s_, hw, a)
    groups_ = {}
    for a in range(len(raw)):
        groups_.setdefault(find(a), []).append(a)
    joints = []                                            # (point, {member: parameter})
    for cl in groups_.values():
        thr = [raw[a][4] for a in cl if raw[a][5]]         # points on through members' axes win
        pt = np.mean(thr or [raw[a][4] for a in cl], axis=0)
        par = {}
        for a in cl:
            for m_, s_ in ((raw[a][0], raw[a][1]), (raw[a][2], raw[a][3])):
                par.setdefault(m_, []).append(s_)
        par = {m_: (float(np.round(np.mean(v_))) if all(min(x, 1 - x) < 1e-6 for x in v_) else float(np.mean(v_)))
               for m_, v_ in par.items()}
        joints.append((pt, par))
        for m_, s_ in par.items():
            cuts[m_].append(s_)
    h = float(job["size"])
    nodes, conns, node_s = [], [], []
    jnode = {}
    for k, (pt, par) in enumerate(joints):
        jnode[k] = len(nodes)
        nodes.append(pt)
        m0 = min(par)
        node_s.append((m0, par[m0]))
    per_member_nodes = []
    for i, mm in enumerate(mem):
        ss = sorted(set(round(x, 9) for x in cuts[i]))
        ids, params = [], []
        for a, b in zip(ss[:-1], ss[1:]):
            n_el = max(1, int(np.ceil((b - a) * mm["L"] / h)))
            for q in range(n_el + (1 if b == ss[-1] else 0)):
                params.append(a + (b - a) * q / n_el)
        for sv in params:
            hit = [k for k, (_pt, par) in enumerate(joints) if i in par and abs(par[i] - sv) < 1e-8]
            if hit:
                ids.append(jnode[hit[0]])
            else:
                ids.append(len(nodes))
                nodes.append(mm["p0"] + sv * (mm["p1"] - mm["p0"]))
                node_s.append((i, sv))
        conns.append(np.c_[ids[:-1], ids[1:]])
        per_member_nodes.append((ids, params))
    nodes = np.array(nodes)

    samples = {}

    def face_nodes(f):
        """(member, node ids, weights) a face acts on: an end face its end node; a side face the member's nodes
        along the face's OWN extent (the unbounded projection took every node of the member - review 2026-12-24),
        weighted by tributary length (a full share at the end nodes put 1/n of a load into the supports)."""
        f = int(f)
        owner = [k for k, mm in enumerate(mem) if f in [tg for _d, tg in
                                                         gmsh.model.getBoundary([(3, mm["body"])], oriented=False)]]
        if not owner:
            raise SystemExit(f"Face {f} is not a face of a beam member")
        k = owner[0]
        ids, prm = per_member_nodes[k]
        prm = np.asarray(prm, float)
        if f not in samples:
            samples[f] = _face_samples(gmsh, f)
        X, dA = samples[f]
        ax = mem[k]["axis"]
        nsum = dA.sum(axis=0)
        if np.linalg.norm(nsum) > 0.5 * np.linalg.norm(dA, axis=1).sum() and \
                abs(nsum @ ax) > 0.9 * np.linalg.norm(nsum):          # an end face: the member's nearest end node
            d = np.linalg.norm(nodes[[ids[0], ids[-1]]] - X.mean(axis=0), axis=1)
            return k, [ids[0] if d[0] <= d[1] else ids[-1]], np.ones(1)
        L = mem[k]["L"]
        E = _face_edge_points(gmsh, f)                    # the face's extent along the member, as a parameter
        sx = ((E if len(E) else X) - mem[k]["p0"]) @ ax / L
        lo, hi = float(sx.min()), float(sx.max())
        tol = 0.02 * h / L
        w = np.zeros(len(ids))
        for e in range(len(ids) - 1):
            a, b = prm[e], prm[e + 1]
            if a >= lo - tol and b <= hi + tol:
                w[e] += 0.5 * (b - a)
                w[e + 1] += 0.5 * (b - a)
        if not w.any():                                    # a face shorter than an element: at its centre
            sc = float(np.clip(np.mean(((X - mem[k]["p0"]) @ ax) / L), prm[0], prm[-1]))
            e = int(np.clip(np.searchsorted(prm, sc) - 1, 0, len(ids) - 2))
            a, b = prm[e], prm[e + 1]
            w[e], w[e + 1] = (b - sc) / (b - a), (sc - a) / (b - a)
        on = np.flatnonzero(w > 0)
        return k, [ids[i] for i in on], w[on]

    bcs, forces, grav = [], [], [0.0, 0.0, 0.0]
    for fx in job.get("fixtures", []):
        ids = sorted({n for f in fx["faces"] for n in face_nodes(f)[1]})
        if fx["kind"] == "roller":
            raise SystemExit("Roller fixtures are not available on beams: use Fixed X / Y / Z")
        bcs.append({"nodes": ids, "dofs": DOFS[fx["kind"]]})
    for ld in job.get("loads", []):
        if ld["kind"] == "gravity":
            dv = np.asarray(ld["direction"], float)
            grav = (dv / np.linalg.norm(dv) * float(ld["value"]) * 1000.0 + np.asarray(grav)).tolist()
            continue
        if ld["kind"] not in ("force", "pressure"):
            raise SystemExit(f"Load kind {ld['kind']} is not available on beams")
        acc = {}
        areas = {int(f): occ.getMass(2, int(f)) for f in ld["faces"]}
        for f in ld["faces"]:
            f = int(f)
            _k, ids, w = face_nodes(f)
            if ld["kind"] == "force":                     # the total force, shared by the faces' areas
                dv = np.asarray(ld["direction"], float)
                Ff = dv / np.linalg.norm(dv) * float(ld["value"]) * areas[f] / sum(areas.values())
            else:
                # a pressure acts with the face's integrated, outward area vector: the normal at one point gave a
                # round bar's whole side face a net 314 N instead of 0 (review 2026-12-24)
                X, dA = samples[f]
                k0 = int(np.argmax(np.linalg.norm(dA, axis=1)))
                n0 = dA[k0] / np.linalg.norm(dA[k0])
                eps = 1e-3 * max(mem[_k]["size"], 1e-3)
                inside = any(gmsh.model.isInside(3, v, (X[k0] + eps * n0).tolist()) for v in vols)
                Ff = -float(ld["value"]) * dA.sum(axis=0) * (-1.0 if inside else 1.0)     # into the face
            for n_, wi in zip(ids, w / w.sum()):
                acc[n_] = acc.get(n_, 0.0) + Ff * wi
        forces += [{"nodes": [int(n_)], "F": [*np.asarray(v_, float).tolist(), 0.0, 0.0, 0.0]}
                   for n_, v_ in sorted(acc.items())]
    gmsh.finalize()
    out = {"nodes": nodes, "members": json.dumps([{k: (v.tolist() if isinstance(v, np.ndarray) else v)
                                                    for k, v in mm.items()} for mm in mem]),
           "conns": json.dumps([c.tolist() for c in conns]), "node_s": np.array(node_s, float),
           "bcs": json.dumps(bcs), "forces": json.dumps(forces), "gravity": np.asarray(grav, float),
           "joints": len(joints)}
    np.savez(out_path, **out)


def build(geometry, bodies, size, fixtures, loads, workdir):
    from ...core import runctl
    os.makedirs(workdir, exist_ok=True)
    job = os.path.join(workdir, "frame_job.json")
    out = os.path.join(workdir, "frame.npz")
    with open(job, "w", encoding="utf-8") as fh:
        json.dump({"geometry": geometry, "bodies": list(bodies), "size": size, "fixtures": fixtures,
                   "loads": loads}, fh)
    if os.path.exists(out):
        os.remove(out)
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    with runctl.stage("meshing"):
        p = runctl.run([sys.executable, "-m", "solverstudio.modules.shells.members", job, out], capture_output=True,
                       text=True, cwd=root, creationflags=flags, env={**os.environ, "PYTHONPATH": root})
    if p.returncode != 0 or not os.path.exists(out):
        msg = ((p.stderr or "") + (p.stdout or "")).strip().splitlines()
        raise RuntimeError("Frame setup failed: " + (msg[-1] if msg else "no output"))
    z = np.load(out, allow_pickle=False)
    d = {k: z[k] for k in z.files}
    for k in ("members", "conns", "bcs", "forces"):
        d[k] = json.loads(str(d[k]))
    d["conns"] = [np.asarray(c, int) for c in d["conns"]]
    return d


def to_model(d, material, analysis="static", n_modes=6):
    from .model import ShellModel
    beams = [{"conn": c, "section": mm["section"], "orient": mm["y"], "name": f"body {mm['body']}"}
             for c, mm in zip(d["conns"], d["members"])]
    return ShellModel(nodes=d["nodes"], beams=beams, E=float(material["E"]) * 1000.0, nu=float(material["nu"]),
                      rho=float(material.get("density", 7850.0)) * 1e-12, bcs=d["bcs"], forces=d["forces"],
                      gravity=d["gravity"].tolist(), analysis=analysis, n_modes=n_modes)


if __name__ == "__main__":
    _child(sys.argv[1], sys.argv[2])
