"""The "Shells (thin parts)" structural study: glue between the workspace and the shell solvers.

The study's `shell` dict: {"faces": picked faces of one side, "t": thickness mm, "ref": "mid" | "surface",
"analysis": "static" | "frequency" | "buckling", "n_modes": int}. Fixtures and loads are the ordinary face picks.

The results are shown on a display mesh: the shell mid-surface thickened back to the part (two node layers at
+-t/2 along the normal, wedges cut into tetrahedra), so every results view of the solid studies works. Both layers
carry the mid-surface translation; the von Mises stress is the solver's own surface stress on each face.
"""
from __future__ import annotations

import json
import os

import numpy as np

KINDS_FIX = ("fixed", "hinge", "fix_x", "fix_y", "fix_z", "roller")
KINDS_LOAD = ("force", "pressure", "gravity")
ANALYSES = {"static": "Static", "frequency": "Frequency (natural modes)", "buckling": "Buckling (linear)"}


def settings(st) -> dict:
    s = dict(getattr(st, "shell", None) or {})
    s.setdefault("kind", "shell")          # "shell" (picked faces of a sheet) | "frame" (every body a beam member)
    s.setdefault("faces", [])
    s.setdefault("t", 0.0)
    s.setdefault("ref", "mid")
    s.setdefault("analysis", "static")
    s.setdefault("n_modes", 6)
    return s


def issues(st) -> list:
    s = settings(st)
    out = []
    if s["kind"] == "shell" and not s["faces"]:
        out.append("Shells: pick the faces of one side of the thin part (Shell faces)")
    if s["kind"] == "shell" and (not s["t"] or float(s["t"]) <= 0):
        out.append("Shells: give the thickness (mm)")
    if s["kind"] == "frame":
        for f in st.fixtures:
            if f.kind == "roller":
                out.append("Frame: a roller is not available on beams - use Fixed X / Y / Z")
    if not st.fixtures and s["analysis"] != "frequency":
        out.append("Shells: add a fixture")
    for f in st.fixtures:
        if f.kind not in KINDS_FIX:
            out.append(f"Shells: fixture '{f.kind}' is not available on shells")
    for ld in st.loads:
        if ld.kind not in KINDS_LOAD:
            out.append(f"Shells: load '{ld.kind}' is not available on shells")
    if s["analysis"] in ("static", "buckling") and not st.loads:
        out.append("Shells: add a load")
    return out


def available(st) -> list:
    from .run import available as _a
    s = settings(st)
    names = _a()
    grav = any(l.kind == "gravity" for l in st.loads)
    if s["analysis"] == "buckling" or grav:
        names = [n for n in names if n != "Elmer"]       # no buckling / self weight in Elmer's ShellSolver
    return names


def thickness_guess(tess, faces, volume):
    """Thickness of a sheet from its volume and the area of one side: t ~ V / A (exact for a flat plate)."""
    try:
        A = tess.face_area(faces)
        return float(volume) / A if A > 0 and volume else 0.0
    except Exception:  # noqa: BLE001
        return 0.0


def auto_size(tess, faces, t):
    """Automatic shell element size: about 2,500 elements over the picked faces, at least half the thickness.
    (The solids' automatic size follows the whole part's diagonal - for a sheet that left only a few elements across
    a strip, and in-plane modes then differed by 2.4 % between the solvers; at ~1,000 elements on that strip they
    agreed to 0.6 %, bench check_shells_study H2.)"""
    try:
        A = float(tess.face_area(faces))
    except Exception:  # noqa: BLE001
        A = 0.0
    if A <= 0:
        return 0.0
    return max(float(np.sqrt(A / 2500.0)), 0.5 * float(t))


def frame_auto_size(tess):
    """Beam element length for a frame: a fortieth of the part's largest extent (members get >= 1 element each;
    end-loaded Euler-Bernoulli members are exact with one, distributed loads and modes need more)."""
    try:
        P = tess.nodes
        return max(float(np.max(np.ptp(P, axis=0))) / 40.0, 1e-3)
    except Exception:  # noqa: BLE001
        return 10.0


def _wedges_to_tets(bot, top):
    """Each wedge (bottom triangle a b c, top A B C) -> 3 tetrahedra, every quadrilateral face cut through its
    smallest global index (Dompierre et al. 1999), so neighbouring wedges cut a shared face the same way (a
    conformal mesh). The earlier rule cut the two faces next to the smallest index along the other diagonal and was
    not conformal (review 2026-12-24)."""
    tets = []
    for tb, tt in zip(bot, top):
        b6, t6 = [int(x) for x in tb], [int(x) for x in tt]
        if min(t6) < min(b6):                    # the smallest of the six on the bottom
            b6, t6 = t6, b6
        k = int(np.argmin(b6))
        a, b, c = b6[k], b6[(k + 1) % 3], b6[(k + 2) % 3]
        A, B, C = t6[k], t6[(k + 1) % 3], t6[(k + 2) % 3]
        if min(b, C) < min(c, B):
            tets += [[a, b, c, C], [a, b, C, B], [a, B, C, A]]
        else:
            tets += [[a, b, c, B], [a, B, c, C], [a, B, C, A]]
    return np.array(tets, int)


def _tris(conn):
    c = np.asarray(conn, int)
    return c if c.shape[1] == 3 else np.r_[c[:, [0, 1, 2]], c[:, [0, 2, 3]]]


def view_mesh(st, geometry, size, folder, log=None, curvature=12, min_ratio=0.3):
    """Mesh the shell faces (cad.build) and the display mesh; returns MeshData with .shell_data (its npz)."""
    from . import cad
    from ...core.mesher import MeshData
    s = settings(st)
    if s["kind"] == "frame":
        return frame_view_mesh(st, geometry, size, folder, log=log)
    fx = [{"kind": f.kind, "faces": list(f.faces), "name": f.name} for f in st.fixtures]
    ld = [{"kind": l.kind, "faces": list(l.faces), "value": l.value, "direction": list(l.direction), "name": l.name}
          for l in st.loads]
    d = cad.build(geometry, s["faces"], float(s["t"]), size, fx, ld, folder, ref=s["ref"], min_ratio=min_ratio,
                  curvature=curvature)
    P, nn, t = d["nodes"], d["normals"], d["t"]
    n = len(P)
    X = np.r_[P - nn * t / 2, P + nn * t / 2]
    bot_t = np.concatenate([_tris(g["conn"]) for g in d["groups"]])
    tf = np.concatenate([np.full(len(_tris(g["conn"])), int(g["face"])) for g in d["groups"]])
    tets = _wedges_to_tets(bot_t, bot_t + n)
    # surface triangles: the outer layer (+n) and the inner layer (-n, reversed) carry the shell face's tag
    tris = np.r_[bot_t[:, ::-1], bot_t + n]
    tri_face = np.r_[tf, tf]
    faces = sorted(set(int(f) for f in tf))
    path = os.path.join(folder, "shell_display.npz")
    np.savez(path, nodes=X, tets=tets, tet_body=np.ones(len(tets), int), tris=tris, tri_face=tri_face,
             face_body=np.array([[f, 1] for f in faces], int), bodies=np.array([1]), body_names=np.array(["Shell"]))
    sd = os.path.join(folder, "shell_data.npz")
    np.savez(sd, nodes=P, normals=nn, t=t, gravity=d["gravity"],
             groups=json.dumps([{"face": g["face"], "conn": np.asarray(g["conn"]).tolist(),
                                 **({"dir": g["dir"], "dir_nodes": g["dir_nodes"]} if "dir" in g else {})}
                                for g in d["groups"]]),
             bcs=json.dumps(d["bcs"]), forces=json.dumps(d["forces"]), pressures=json.dumps(d["pressures"]))
    m = MeshData(path)
    m.shell_data = sd
    m.shell_n = n
    if log:
        log(f"Shell mesh: {n:,} nodes, {sum(len(g['conn']) for g in d['groups']):,} elements on "
            f"{len(s['faces'])} faces, thickness {t:g} mm ({'mid-surface' if s['ref'] == 'mid' else 'as picked'})")
    return m


def _chains(d):
    """Per member: its node ids in order along the axis."""
    out = []
    for c in d["conns"]:
        c = np.asarray(c, int)
        out.append([int(c[0, 0])] + [int(x) for x in c[:, 1]])
    return out


def frame_view_mesh(st, geometry, size, folder, log=None):
    """Frame: every body is a beam member (members.build); the display mesh is the bodies themselves, meshed with
    coarse tetrahedra, each node tied to its member's axis position and section coordinates."""
    from . import members
    from ...core import mesher
    fx = [{"kind": f.kind, "faces": list(f.faces), "name": f.name} for f in st.fixtures]
    ld = [{"kind": l.kind, "faces": list(l.faces), "value": l.value, "direction": list(l.direction), "name": l.name}
          for l in st.loads]
    d = members.build(geometry, [], size, fx, ld, folder)
    mem = d["members"]
    # display tetrahedra at half the smallest section size, but no finer than ~200,000 elements over all members (one
    # thin rod among big posts asked for millions - review 2026-12-24)
    vol = sum(float(mm.get("volume", 0.0)) for mm in mem)
    disp_size = max(min(mm["size"] for mm in mem) / 2.0, (vol / (0.118 * 200000)) ** (1 / 3), 1e-3)
    m = mesher.run_mesher(geometry, "mesh", disp_size, 0.5, os.path.join(folder, "display"), curvature=0)
    tag = {int(mm["body"]): k for k, mm in enumerate(mem)}
    nb = np.full(len(m.nodes), -1)
    for b in m.bodies:
        nb[m.body_nodes(b)] = tag.get(int(b), -1)
    if (nb < 0).any():
        raise RuntimeError("Frame: every body must be a straight member (a body was not turned into a beam)")
    P = d["nodes"]
    chains = _chains(d)
    # each display node: member k, element j of its chain, position r in [0, 1] along it, section coordinates y, z
    tie = np.zeros((len(m.nodes), 5))
    for k, mm in enumerate(mem):
        ids = np.flatnonzero(nb == k)
        ax, y = np.asarray(mm["axis"], float), np.asarray(mm["y"], float)
        z = np.cross(ax, y)
        ch = np.asarray(chains[k])
        sch = (P[ch] - P[ch[0]]) @ ax
        sx = (m.nodes[ids] - P[ch[0]]) @ ax
        j = np.clip(np.searchsorted(sch, sx) - 1, 0, len(ch) - 2)
        r = np.clip((sx - sch[j]) / np.maximum(sch[j + 1] - sch[j], 1e-12), 0, 1)
        q = m.nodes[ids] - (P[ch[j]] + r[:, None] * (P[ch[j + 1]] - P[ch[j]]))
        tie[ids] = np.c_[np.full(len(ids), k), j, r, q @ y, q @ z]
    sd = os.path.join(folder, "frame_data.npz")
    np.savez(sd, nodes=P, tie=tie, members=json.dumps(mem), conns=json.dumps([np.asarray(c).tolist() for c in d["conns"]]),
             bcs=json.dumps(d["bcs"]), forces=json.dumps(d["forces"]), gravity=d["gravity"])
    m.shell_data = sd
    m.frame = True
    if log:
        log(f"Frame: {len(mem)} members, {int(d['joints'])} joints, {len(P):,} beam nodes; sections: " +
            "; ".join(f"body {mm['body']}: " + (f"{mm['section']['as']['shape']}" if mm["section"].get("as") else
                                                 "general") + f" A {mm['section']['A']:.4g} mm2" for mm in mem))
    return m


def frame_end_forces(mm, P, a, b, u, E, G):
    """Local end forces of one Euler-Bernoulli element a-b from its nodal translations and rotations (global)."""
    from .model import section_props
    sp = section_props(mm["section"])
    ax = P[b] - P[a]
    L = float(np.linalg.norm(ax))
    x = ax / L
    y = np.asarray(mm["y"], float)
    y = y - x * (y @ x)
    y /= np.linalg.norm(y)
    z = np.cross(x, y)
    R = np.array([x, y, z])
    dl = np.r_[R @ u[a, :3], R @ u[a, 3:], R @ u[b, :3], R @ u[b, 3:]]
    EA, GJ, EIz, EIy = E * sp["A"], G * sp["J"], E * sp["Iz"], E * sp["Iy"]
    k = np.zeros((12, 12))
    k[np.ix_([0, 6], [0, 6])] = EA / L * np.array([[1, -1], [-1, 1]])
    k[np.ix_([3, 9], [3, 9])] = GJ / L * np.array([[1, -1], [-1, 1]])
    for (v, th, EI, sg) in ((1, 5, EIz, 1), (2, 4, EIy, -1)):
        ids = [v, th, v + 6, th + 6]
        kk = EI / L ** 3 * np.array([[12, 6 * L, -12, 6 * L], [6 * L, 4 * L * L, -6 * L, 2 * L * L],
                                     [-12, -6 * L, 12, -6 * L], [6 * L, 2 * L * L, -6 * L, 4 * L * L]])
        S = np.diag([1, sg, 1, sg])
        k[np.ix_(ids, ids)] = S @ kk @ S
    return k @ dl, sp


def frame_stress(d, r_disp, E, nu):
    """Axial + bending stress at every display node, sigma = N/A - Mz y / Iz + My z / Iy, from the solver's nodal
    translations and rotations (internal forces of each element, linear between its ends)."""
    P = d["nodes"]
    G = E / (2 * (1 + nu))
    chains = _chains(d)
    tie = d["tie"]
    out = np.zeros(len(tie))
    cache = {}
    for i, (k, j, rr, yy, zz) in enumerate(tie):
        k, j = int(k), int(j)
        key = (k, j)
        if key not in cache:
            ch = chains[k]
            f, sp = frame_end_forces(d["members"][k], P, ch[j], ch[j + 1], r_disp, E, G)
            # internal forces: at end a minus the end force, at end b plus it
            Na, Nb = -f[0], f[6]
            Mya, Myb = -f[4], f[10]
            Mza, Mzb = -f[5], f[11]
            cache[key] = (Na, Nb, Mya, Myb, Mza, Mzb, sp)
        Na, Nb, Mya, Myb, Mza, Mzb, sp = cache[key]
        N = Na + rr * (Nb - Na)
        My = Mya + rr * (Myb - Mya)
        Mz = Mza + rr * (Mzb - Mza)
        out[i] = N / sp["A"] - Mz * yy / sp["Iz"] + My * zz / sp["Iy"]
    return out


def frame_run(name, st, mesh, workdir):
    from . import members
    from .run import run_one, supports
    from ..structural.model import StructResult
    import time
    s = settings(st)
    z = np.load(mesh.shell_data, allow_pickle=False)
    d = {k: z[k] for k in z.files}
    for k in ("members", "conns", "bcs", "forces"):
        d[k] = json.loads(str(d[k]))
    d["conns"] = [np.asarray(c, int) for c in d["conns"]]
    m = members.to_model(d, st.material, analysis=s["analysis"], n_modes=int(s["n_modes"]))
    why = supports(name, m)
    if why:
        raise RuntimeError(f"{name} is not used for this frame: {why}")
    t0 = time.time()
    r = run_one(name, m, workdir)
    res = StructResult(solver=r.solver, nodes=mesh.nodes)
    chains = _chains(d)
    tie = d["tie"]

    frame_axes = [(np.asarray(mm["y"], float), np.cross(np.asarray(mm["axis"], float), np.asarray(mm["y"], float)))
                  for mm in d["members"]]

    def to_display(u, rot=False):
        """Beam node results -> display nodes; with rotations the section turns with them (theta x r), so a member
        in torsion shows its twist (translations alone showed none - review 2026-12-24)."""
        out = np.zeros((len(tie), 3))
        for i, (k, j, rr, yy, zz) in enumerate(tie):
            ch = chains[int(k)]
            a, b = ch[int(j)], ch[int(j) + 1]
            out[i] = (1 - rr) * u[a, :3] + rr * u[b, :3]
            if rot:
                yv, zv = frame_axes[int(k)]
                out[i] += np.cross((1 - rr) * u[a, 3:6] + rr * u[b, 3:6], yy * yv + zz * zv)
        return out
    if r.disp is not None:
        has_rot = r.disp.shape[1] >= 6 and float(np.abs(r.disp[:, 3:]).max()) > 0   # CalculiX: translations only
        res.disp = to_display(r.disp, rot=has_rot)
        if has_rot:
            res.vm = np.abs(frame_stress(d, r.disp, m.E, m.nu))
            res.notes.append("Beam stress: axial + bending (|N/A - Mz y/Iz + My z/Iy|); shear and torsion stresses "
                             "are not included")
        else:
            res.notes.append(f"{name} gives no nodal rotations for beams here: no beam stress from it")
    if r.freqs is not None:
        res.freqs = [float(f) for f in r.freqs]
    if r.factors is not None:
        res.factors = [float(f) for f in sorted(r.factors, key=abs)]
    if r.modes is not None and len(r.modes):
        res.modes = [to_display(np.c_[md, np.zeros_like(md)]) for md in r.modes]
    res.seconds = time.time() - t0
    res.shell = {"frame": True}
    return res


def load_data(path):
    z = np.load(path, allow_pickle=False)
    d = {k: z[k] for k in z.files}
    for k in ("groups", "bcs", "forces", "pressures"):
        d[k] = json.loads(str(d[k]))
    for g in d["groups"]:
        g["conn"] = np.asarray(g["conn"], int)
    d["t"] = float(d["t"])
    return d


def run(name, st, mesh, workdir, log=None):
    if getattr(mesh, "frame", False) or settings(st)["kind"] == "frame":
        return frame_run(name, st, mesh, workdir)
    from . import cad
    from .run import run_one
    from ..structural.model import StructResult
    s = settings(st)
    sd = getattr(mesh, "shell_data", None) or os.path.join(os.path.dirname(mesh.path), "shell_data.npz")
    d = load_data(sd)
    m = cad.to_model(d, st.material, analysis=s["analysis"], n_modes=int(s["n_modes"]))
    m.options["normals"] = d["normals"].tolist()
    import time
    t0 = time.time()
    r = run_one(name, m, workdir)
    n = len(d["nodes"])
    res = StructResult(solver=r.solver, nodes=mesh.nodes)
    if r.disp is not None:
        u = r.disp[:, :3]
        res.disp = np.r_[u, u]
        if r.vm_bot is not None:
            res.vm = np.r_[r.vm_bot, r.vm_top]
    if r.freqs is not None:
        res.freqs = [float(f) for f in r.freqs]
    if r.factors is not None:
        res.factors = [float(f) for f in sorted(r.factors, key=abs)]
    if r.modes is not None and len(r.modes):
        res.modes = [np.r_[md, md] for md in r.modes]
    if r.extra.get("note"):
        res.notes.append(r.extra["note"])
    res.seconds = time.time() - t0
    res.shell = {"n_mid": n, "t": d["t"]}
    return res


def key_outputs(st, r) -> dict:
    s = settings(st)
    out = {}
    if s["analysis"] == "static" and r.disp is not None:
        out["max displacement (mm)"] = float(np.linalg.norm(r.disp, axis=1).max())
        if r.vm is not None:
            out["max von Mises stress on the faces (MPa)"] = float(np.nanmax(r.vm))
    if s["analysis"] == "frequency" and r.freqs:
        for i, f in enumerate(r.freqs[:int(s["n_modes"])]):
            out[f"mode {i + 1} (Hz)"] = float(f)
    if s["analysis"] == "buckling" and r.factors:
        for i, f in enumerate(r.factors[:int(s["n_modes"])]):
            out[f"buckling factor {i + 1}"] = float(f)
    return out
