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
    s.setdefault("faces", [])
    s.setdefault("t", 0.0)
    s.setdefault("ref", "mid")
    s.setdefault("analysis", "static")
    s.setdefault("n_modes", 6)
    return s


def issues(st) -> list:
    s = settings(st)
    out = []
    if not s["faces"]:
        out.append("Shells: pick the faces of one side of the thin part (Shell faces)")
    if not s["t"] or float(s["t"]) <= 0:
        out.append("Shells: give the thickness (mm)")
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


def _wedges_to_tets(bot, top):
    """Each triangle (bottom a b c, top A B C) -> 3 tetrahedra, split by the lowest global index so that
    neighbouring wedges cut their shared quadrilateral faces the same way (a conformal mesh)."""
    tets = []
    for (a, b, c), (A, B, C) in zip(bot, top):
        v = [a, b, c]
        k = int(np.argmin(v))                    # rotate so the smallest index is first
        a, b, c = v[k], v[(k + 1) % 3], v[(k + 2) % 3]
        A, B, C = [A, B, C][k], [A, B, C][(k + 1) % 3], [A, B, C][(k + 2) % 3]
        tets.append([a, b, c, A])
        if min(b, C) < min(B, c):
            tets.append([b, c, A, C])
            tets.append([b, C, A, B])
        else:
            tets.append([b, c, A, B])
            tets.append([c, A, B, C])
    return np.array(tets, int)


def _tris(conn):
    c = np.asarray(conn, int)
    return c if c.shape[1] == 3 else np.r_[c[:, [0, 1, 2]], c[:, [0, 2, 3]]]


def view_mesh(st, geometry, size, folder, log=None, curvature=12, min_ratio=0.3):
    """Mesh the shell faces (cad.build) and the display mesh; returns MeshData with .shell_data (its npz)."""
    from . import cad
    from ...core.mesher import MeshData
    s = settings(st)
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
