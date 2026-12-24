"""Keep a study's face picks when its CAD file changes (P3).

A CAD system renumbers faces when the part is edited, so a study that keeps face numbers would put its loads on the
wrong faces after the file changed. Each study therefore keeps a fingerprint of the faces of the geometry it was set
up on (body, area, centroid, area-weighted normal, extent); when the file is different, every face the study uses is
matched to the new geometry by those fingerprints and the study is rewritten with the new numbers. The report says,
face by face, what was matched (unchanged, moved or resized) and what could not be found - a lost face is removed
from its feature, and the study is refused (preflight) until it is picked again.
"""
from __future__ import annotations

import numpy as np

SAME, CHANGED = 0.02, 0.35          # match scores: below SAME the face is unchanged, below CHANGED still the same face


def signatures(tess) -> dict:
    """Fingerprints of every face and body of a tessellation (MeshData of mode 'tess')."""
    P = np.asarray(tess.nodes, float)
    diag = float(np.linalg.norm(P.max(0) - P.min(0))) or 1.0
    faces = {}
    fb = {int(f): int(b) for f, b in np.asarray(tess.face_body)}
    for f in tess.faces:
        t = tess.face_tris([f])
        if not len(t):
            continue
        a, b, c = P[t[:, 0]], P[t[:, 1]], P[t[:, 2]]
        cr = np.cross(b - a, c - a)
        ar = 0.5 * np.linalg.norm(cr, axis=1)
        A = float(ar.sum())
        cen = ((a + b + c) / 3 * ar[:, None]).sum(0) / max(A, 1e-300)
        n = cr.sum(0)
        nn = float(np.linalg.norm(n))
        pts = P[np.unique(t)]
        faces[int(f)] = {"body": fb.get(int(f), -1), "area": A, "c": cen.tolist(),
                         "n": (n / nn).tolist() if nn > 1e-9 * max(A, 1e-300) else [0.0, 0.0, 0.0],
                         "lo": pts.min(0).tolist(), "hi": pts.max(0).tolist()}
    bodies = {}
    for bd in tess.bodies:
        fs = [f for f, s in faces.items() if s["body"] == int(bd)]
        if not fs:
            continue
        lo = np.min([faces[f]["lo"] for f in fs], axis=0)
        hi = np.max([faces[f]["hi"] for f in fs], axis=0)
        A = sum(faces[f]["area"] for f in fs)
        bodies[int(bd)] = {"c": ((lo + hi) / 2).tolist(), "lo": lo.tolist(), "hi": hi.tolist(), "area": A,
                           "nfaces": len(fs)}
    return {"faces": faces, "bodies": bodies, "diag": diag}


def _score(o, n, diag):
    """0 = identical; grows with the centroid's move (in part diagonals), the normal's turn and the area change."""
    dc = np.linalg.norm(np.asarray(o["c"]) - np.asarray(n["c"])) / diag
    no, nn = np.asarray(o["n"]), np.asarray(n["n"])
    dn = 0.0 if (np.linalg.norm(no) == 0 or np.linalg.norm(nn) == 0) else float(1 - np.clip(no @ nn, -1, 1))
    if np.linalg.norm(no) == 0 and np.linalg.norm(nn) != 0 or np.linalg.norm(nn) == 0 and np.linalg.norm(no) != 0:
        dn = 0.5                                  # a closed curved face became an open one (or back)
    da = abs(np.log(max(n["area"], 1e-300) / max(o["area"], 1e-300)))
    # extents: a face that grew along its plane keeps its normal but its box changes - weighed lightly
    dbox = (np.linalg.norm(np.asarray(o["lo"]) - np.asarray(n["lo"])) +
            np.linalg.norm(np.asarray(o["hi"]) - np.asarray(n["hi"]))) / (2 * diag)
    return float(dc + dn + 0.25 * da + 0.25 * dbox)


def match_bodies(old, new):
    """old body -> new body (by box centre and size; greedy, one to one)."""
    diag = max(old["diag"], new["diag"])
    pairs = []
    for bo, so in old["bodies"].items():
        for bn, sn in new["bodies"].items():
            d = (np.linalg.norm(np.asarray(so["c"]) - np.asarray(sn["c"])) +
                 0.5 * np.linalg.norm((np.asarray(so["hi"]) - np.asarray(so["lo"])) -
                                      (np.asarray(sn["hi"]) - np.asarray(sn["lo"])))) / diag
            pairs.append((d, int(bo), int(bn)))
    out, used = {}, set()
    for d, bo, bn in sorted(pairs):
        if bo in out or bn in used or d > 0.5:
            continue
        out[bo] = bn
        used.add(bn)
    return out


def match_faces(old, new, faces):
    """For the old faces asked for: {old face: (new face or None, score, status)} with status 'same' | 'changed' |
    'lost'. Faces are matched one to one within the matched body, best scores first."""
    diag = max(old["diag"], new["diag"])
    bmap = match_bodies(old, new)
    cand = []
    for fo in faces:
        so = old["faces"].get(str(fo)) or old["faces"].get(int(fo))
        if so is None:
            continue
        bn = bmap.get(int(so["body"]))
        for fn, sn in new["faces"].items():
            if bn is not None and int(sn["body"]) != bn:
                continue
            cand.append((_score(so, sn, diag), int(fo), int(fn)))
    out, used = {}, set()
    for sc, fo, fn in sorted(cand):
        if fo in out or fn in used or sc > CHANGED:
            continue
        out[fo] = (fn, sc, "same" if sc <= SAME else "changed")
        used.add(fn)
    for fo in faces:
        out.setdefault(int(fo), (None, float("inf"), "lost"))
    return out


def _sig_keys(sig):
    """JSON turns face numbers into strings: normalise to int keys."""
    return {"faces": {int(k): v for k, v in sig["faces"].items()},
            "bodies": {int(k): v for k, v in sig["bodies"].items()}, "diag": sig["diag"]}


def used_faces(study) -> list:
    """Every face number the study refers to."""
    fs = set()
    for f in study.fixtures:
        fs.update(int(x) for x in f.faces)
    for ld in study.loads:
        fs.update(int(x) for x in (ld.faces or []))
    sh = getattr(study, "shell", None) or {}
    fs.update(int(x) for x in sh.get("faces", []))
    for cp in getattr(study, "contact_pairs", None) or []:
        fs.update(int(x) for x in cp.get("slave", []) + cp.get("master", []))
    cr = getattr(study, "crack", None) or {}
    for k in ("faces", "ligament"):
        fs.update(int(x) for x in cr.get(k, []) or [])
    for p in ((getattr(study, "vibro", None) or {}).get("plates") or []):
        fs.update(int(x) for x in p.get("faces", []))
    return sorted(fs)


def remap(study, old_sig, new_sig):
    """Rewrite the study's face numbers (and per-body materials) for the new geometry. Returns (report lines, lost
    count). Lost faces are removed from their features; a feature left without faces is kept (and refused by
    preflight) so that the user sees it and picks its faces again."""
    old, new = _sig_keys(old_sig), _sig_keys(new_sig)
    fm = match_faces(old, new, used_faces(study))
    bm = match_bodies(old, new)
    report, lost = [], 0

    def tr(lst, what):
        nonlocal lost
        out = []
        for f in lst:
            fn, sc, status = fm.get(int(f), (None, 0, "lost"))
            if fn is None:
                lost += 1
                report.append(f"{what}: face {f} NOT FOUND in the new geometry - pick it again")
            else:
                out.append(fn)
                if status == "changed":
                    report.append(f"{what}: face {f} -> {fn} (moved or resized; check it)")
                elif fn != f:
                    report.append(f"{what}: face {f} -> {fn} (renumbered, unchanged)")
        return out
    for i, f in enumerate(study.fixtures):
        f.faces = tr(f.faces, f"Fixture {f.name or i + 1}")
    for i, ld in enumerate(study.loads):
        if ld.faces:
            ld.faces = tr(ld.faces, f"Load {ld.name or i + 1}")
    sh = getattr(study, "shell", None)
    if sh and sh.get("faces"):
        sh["faces"] = tr(sh["faces"], "Shell faces")
    for i, cp in enumerate(getattr(study, "contact_pairs", None) or []):
        cp["slave"] = tr(cp.get("slave", []), f"Contact {i + 1} (A)")
        cp["master"] = tr(cp.get("master", []), f"Contact {i + 1} (B)")
    cr = getattr(study, "crack", None)
    if cr:
        for k in ("faces", "ligament"):
            if cr.get(k):
                cr[k] = tr(cr[k], f"Crack {k}")
    for i, p in enumerate(((getattr(study, "vibro", None) or {}).get("plates") or [])):
        p["faces"] = tr(p.get("faces", []), f"Plate {i + 1}")
    bmat = getattr(study, "body_materials", None)
    if bmat:
        newm = {}
        for k, v in bmat.items():
            bn = bm.get(int(k))
            if bn is None:
                report.append(f"Material of body {k}: the body is NOT FOUND - its own material is dropped")
            else:
                newm[str(bn)] = v
                if bn != int(k):
                    report.append(f"Material of body {k} -> body {bn}")
        study.body_materials = newm
    return report, lost


def lost_issues(study) -> list:
    """Features left without faces by a CAD change (for preflight)."""
    out = []
    for i, f in enumerate(study.fixtures):
        if not f.faces:
            out.append(f"Fixture {f.name or i + 1} has no faces (lost in a CAD change?): pick them again")
    for i, ld in enumerate(study.loads):
        if ld.kind not in ("gravity",) and not ld.faces and ld.kind != "pressure_field":
            out.append(f"Load {ld.name or i + 1} has no faces (lost in a CAD change?): pick them again")
    return out
