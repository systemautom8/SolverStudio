"""Beams from the solid members of a frame (a weldment): every picked body that is a straight bar of constant section
becomes a beam along its axis.

    python -m solverstudio.modules.shells.members job.json out.npz      (child process: gmsh)

For each body: the axis is the principal axis of least inertia through the centroid; the ends are the body's extreme
vertices along it; the section is the body cut at mid-length (gmsh OCC intersect), meshed and measured by
section.properties (A, principal second moments, Saint-Venant J). A body whose volume differs from A x L by more
than 2 % is refused (not a straight member of constant section).

Joints: two members whose axes pass within 0.6 x the larger section size of each other are joined at the middle of
their closest points (the usual "members meet at their axes" weldment model); the shared node is the joint.
Fixtures / loads are face picks: an END face (normal along the axis) acts on the member's end node, a SIDE face on
the member's nodes along it.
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
        if abs(sp["A"] * L / V - 1) > 0.02:
            raise SystemExit(f"Body {v}: not a straight member of constant section (section area x length is "
                             f"{(sp['A'] * L / V - 1) * 100:+.1f} % off its volume) - model it as a solid or a shell")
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
        p0 = cen + axis * float(s.min() - (cen - c) @ axis)
        p1 = cen + axis * float(s.max() - (cen - c) @ axis)
        # extreme fibres in the principal frame (for the beam stress at the display nodes)
        zdir = np.cross(axis, ydir)
        mem.append({"body": v, "p0": p0, "p1": p1, "L": L, "axis": axis, "y": ydir, "z": zdir, "cen": cen,
                    "section": {"shape": "general", "A": sp["A"], "Iy": Iy, "Iz": Iz, "J": sp["J"],
                                **({"as": shape} if shape else {})},
                    "size": 2 * rad, "c_max": sp["c_max"], "volume": V})
    # joints between members
    nm = len(mem)
    cuts = [[0.0, 1.0] for _ in range(nm)]
    joints = []                                            # (i, s_i, j, s_j, point)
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
                joints.append((i, si, j, sj, pt))
                cuts[i].append(si)
                cuts[j].append(sj)
    h = float(job["size"])
    nodes, conns, node_s = [], [], []
    jnode = {}
    for k, jt in enumerate(joints):
        jnode[k] = len(nodes)
        nodes.append(jt[4])
        node_s.append((jt[0], jt[1]))
    per_member_nodes = []
    for i, mm in enumerate(mem):
        ss = sorted(set(round(x, 9) for x in cuts[i]))
        ids, params = [], []
        for a, b in zip(ss[:-1], ss[1:]):
            n_el = max(1, int(np.ceil((b - a) * mm["L"] / h)))
            for q in range(n_el + (1 if b == ss[-1] else 0)):
                params.append(a + (b - a) * q / n_el)
        for sv in params:
            hit = [k for k, jt in enumerate(joints) if (jt[0] == i and abs(jt[1] - sv) < 1e-9) or
                   (jt[2] == i and abs(jt[3] - sv) < 1e-9)]
            if hit:
                ids.append(jnode[hit[0]])
            else:
                ids.append(len(nodes))
                nodes.append(mm["p0"] + sv * (mm["p1"] - mm["p0"]))
                node_s.append((i, sv))
        conns.append(np.c_[ids[:-1], ids[1:]])
        per_member_nodes.append((ids, params))
    nodes = np.array(nodes)

    def face_nodes(f):
        """(member, node ids) a face acts on."""
        f = int(f)
        owner = [k for k, mm in enumerate(mem) if f in [tg for _d, tg in
                                                         gmsh.model.getBoundary([(3, mm["body"])], oriented=False)]]
        if not owner:
            raise SystemExit(f"Face {f} is not a face of a beam member")
        k = owner[0]
        ids, _p = per_member_nodes[k]
        uv = gmsh.model.getParametrization(2, f, list(mem[k]["cen"]))
        nrm = np.asarray(gmsh.model.getNormal(f, uv))
        P = nodes[ids]
        if abs(nrm @ mem[k]["axis"]) > 0.9:               # an end face: the member's nearest end node
            q, _ = gmsh.model.getClosestPoint(2, f, P.ravel().tolist())
            d = np.linalg.norm(np.asarray(q).reshape(-1, 3) - P, axis=1)
            return k, [ids[int(np.argmin(d))]]
        q, _ = gmsh.model.getClosestPoint(2, f, P.ravel().tolist())
        d = np.linalg.norm(np.asarray(q).reshape(-1, 3) - P, axis=1)
        return k, [ids[i] for i in np.flatnonzero(d <= 1.05 * mem[k]["c_max"])]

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
        ids = sorted({n for f in ld["faces"] for n in face_nodes(f)[1]})
        if ld["kind"] == "force":
            dv = np.asarray(ld["direction"], float)
            F = dv / np.linalg.norm(dv) * float(ld["value"])
        elif ld["kind"] == "pressure":
            F = np.zeros(3)
            for f in ld["faces"]:
                ets, _e, _n = gmsh.model.mesh.getElements(2, int(f)) if False else ([], [], [])
                A = occ.getMass(2, int(f))
                cf = occ.getCenterOfMass(2, int(f))
                uv = gmsh.model.getParametrization(2, int(f), list(cf))
                nrm = np.asarray(gmsh.model.getNormal(int(f), uv))
                inside = any(gmsh.model.isInside(3, v, list(np.asarray(cf) + 1e-3 * nrm)) for v in vols)
                F += -float(ld["value"]) * A * (-nrm if inside else nrm)       # into the face
        else:
            raise SystemExit(f"Load kind {ld['kind']} is not available on beams")
        forces += [{"nodes": [int(n)], "F": [*(F / len(ids)).tolist(), 0.0, 0.0, 0.0]} for n in ids]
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
