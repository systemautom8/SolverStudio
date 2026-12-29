"""The parts of an assembly: joining them where they touch, and telling the user where they do not.

The bodies of a CAD file are imprinted on each other (Gmsh, OpenCASCADE): where two parts touch they get one shared face,
the mesh runs through it, and the parts are bonded there (or in contact, if the study says so). The kernel calls parts
touching when they are within 2e-7 mm of each other. Until 2026-12-25 everything else was left as it was, without a word
(measured with two blocks and with a pin in a hole, tests/check_cad_parts.py):

  a gap of 0.000001 mm               not joined, one part loose. With a load on it the solvers answered 5e10 to 1e13 mm; with
                                     the load on the other part all five agreed on a model that lacked it: VERIFIED
  a turn of 0.000001 degrees         joined along one edge: a hinge
  0.000001 mm deep in each other     the shared space became a third part with the study's material and flat elements. With a
                                     pin in its hole the mesh failed

CAD programs round positions, so exact contact is luck. Therefore:
  * parts that miss each other by less than CLOSE are joined: that is rounding, no fit is so close;
  * where two parts lie deeper in each other, the smaller one keeps the shared space (a pin, a screw, an insert);
  * every larger gap stays open.
The user reads which parts were joined that way, which are not joined, and how far away the nearest part is.
"""
from __future__ import annotations

import time

import numpy as np

CLOSE = 1e-3            # mm. The closest running fit of ISO 286 (H/g) leaves 0.002 mm of play up to 3 mm diameter, 0.004 up to
#                         6 mm, 0.005 up to 10 mm: ISO 286-1:1988, System of limits and fits, table 2, deviation g; read in the
#                         identical IS 919-1:1993, page 12, https://law.resource.org/pub/in/bis/S01/is.919.1.1993.pdf
THIN = 0.02             # and never more than this share of the thinnest part (foils, coatings; thickness = 2 volume / surface)
NEAR = 0.1              # mm: parts that hang together elsewhere but have such a gap between them are mentioned
MOST = 5                # sentences of one kind, then the rest is only counted
PATIENCE = 10.0         # s for measuring gaps in a large assembly; after that the sentences say "at most"


def _vols(gmsh):
    return [int(t) for _d, t in gmsh.model.getEntities(3)]


def _faces(gmsh, v):
    return [int(f) for f in gmsh.model.getAdjacencies(3, v)[1]]


def _volume(gmsh, v):
    return abs(float(gmsh.model.occ.getMass(3, v)))


def _surface(gmsh, v):
    return max(sum(float(gmsh.model.occ.getMass(2, f)) for f in _faces(gmsh, v)), 1e-300)


def _boxes(gmsh, dim, tags):
    return {t: np.array(gmsh.model.getBoundingBox(dim, t), float) for t in tags}


def _apart(a, b):
    """Distance of two boxes: what is in them is at least this far apart."""
    return float(np.linalg.norm(np.clip(np.maximum(a[:3] - b[3:], b[:3] - a[3:]), 0, None)))


def _gap(gmsh, a, b, end):
    """(distance of two bodies, the point halfway, True if it was measured to the end). Face by face, the nearest boxes
    first: the kernel's own distance of two solids tries all pairs (160 s for parts with 663 and 304 faces)."""
    fa, fb = _faces(gmsh, a), _faces(gmsh, b)
    A, B = (np.array([gmsh.model.getBoundingBox(2, f) for f in fs], float)[(slice(None), None) if k == 0 else (None, slice(None))]
            for k, fs in enumerate((fa, fb)))
    low = np.linalg.norm(np.clip(np.maximum(A[..., :3] - B[..., 3:], B[..., :3] - A[..., 3:]), 0, None), axis=2)
    best, mid = np.inf, None
    for k in np.argsort(low, axis=None):
        i, j = np.unravel_index(k, low.shape)
        if low[i, j] >= best:
            break
        d, *x = gmsh.model.occ.getDistance(2, fa[i], 2, fb[j])
        if d < best:
            best, mid = float(d), (np.array(x[:3]) + np.array(x[3:])) / 2
        if time.time() > end:
            return best, mid, False
    return best, mid, True


def _between(gmsh, a, b, mid, joined):
    """True if a third part fills the gap: two plates with a foil or a glue layer between them, joined to both."""
    both = [v for p in joined for v in p if v not in (a, b) and _pair(a, v) in joined and _pair(b, v) in joined]
    return any(gmsh.model.isInside(3, v, mid.tolist()) for v in set(both))


def _pair(a, b):
    return (min(a, b), max(a, b))


def _joined(gmsh, vols):
    """The pairs of bodies that share a face."""
    own = {}
    for v in vols:
        for f in _faces(gmsh, v):
            own.setdefault(f, []).append(v)
    return {_pair(*o) for o in own.values() if len(o) == 2}


def _facing(gmsh, a, b, lim):
    """True if a face of a runs along a face of b no further away than lim. Parts that meet in an edge or a corner have none."""
    fa, fb = _boxes(gmsh, 2, _faces(gmsh, a)), _boxes(gmsh, 2, _faces(gmsh, b))
    for f, p in fa.items():
        for g, q in fb.items():
            over = np.minimum(p[3:], q[3:]) - np.maximum(p[:3], q[:3])
            if over.min() >= -2 * lim and (over > 20 * lim).sum() >= 2 and gmsh.model.occ.getDistance(2, f, 2, g)[0] <= lim:
                return True
    return False


def _imprint(gmsh, vols, tol=0.0):
    """Fragment the bodies; tol: what lies closer together counts as touching. Returns {new body: the old bodies it belongs
    to}. The names go along (the kernel forgets the name of a part whose faces were cut)."""
    names = {v: gmsh.model.getEntityName(3, v) for v in vols}
    gmsh.option.setNumber("Geometry.ToleranceBoolean", tol)
    try:
        _out, parts = gmsh.model.occ.fragment([(3, v) for v in vols], [])
    finally:
        gmsh.option.setNumber("Geometry.ToleranceBoolean", 0.0)
    gmsh.model.occ.synchronize()
    of = {}
    for v, pieces in zip(vols, parts):
        for d, t in pieces:
            if d == 3:
                of.setdefault(int(t), []).append(v)
    for t, vs in of.items():
        if names[vs[0]]:
            gmsh.model.setEntityName(3, t, names[vs[0]])
    return of


def join(gmsh, geometry, vols):
    """Imprint the bodies on each other. Returns (bodies, done), done is for remarks(). The picture and the meshes of all
    solvers must come through here, so that they number the faces alike."""
    occ = gmsh.model.occ
    if len(vols) < 2:
        return vols, None
    if geometry.get("kind") != "file":                           # solids made by a window or a test: as they are given
        occ.fragment([(3, v) for v in vols], [])
        occ.synchronize()
        return _vols(gmsh), None
    if not occ.getEntities(3):                                   # an STL: closed surfaces, each on its own
        return vols, {"stl": len(vols)}
    size, volume = _boxes(gmsh, 3, vols), {v: _volume(gmsh, v) for v in vols}
    lim = min(CLOSE, THIN * min(2 * volume[v] / _surface(gmsh, v) for v in vols))
    of = _imprint(gmsh, vols)
    now = _vols(gmsh)
    deep, thin = {}, {}                                          # {larger body: {smaller body: volume of the shared space}}
    for t, vs in of.items():
        shared = _volume(gmsh, t) if len(vs) > 1 else 0.0
        for k, a in enumerate(vs):
            for b in vs[k + 1:]:
                big, small = (a, b) if (volume[a], -a) > (volume[b], -b) else (b, a)
                into = deep if 2 * shared / _surface(gmsh, t) > lim else thin
                into.setdefault(big, {})[small] = into.get(big, {}).get(small, 0.0) + shared
    before = {_pair(a, b) for x, y in _joined(gmsh, now) for a in of.get(x, []) for b in of.get(y, []) if a != b}
    whole = {v: next((t for t, vs in of.items() if vs == [v]), None) for v in vols}
    hair = [(a, b) for k, a in enumerate(vols) for b in vols[k + 1:] if (a, b) not in before and whole[a] and whole[b]
            and _apart(size[a], size[b]) <= lim and _facing(gmsh, whole[a], whole[b], lim)]
    if not (deep or thin or hair):
        return now, {}
    every = {g: {**thin.get(g, {}), **deep.get(g, {})} for g in {**thin, **deep}}
    for cut, tol in ([(deep, 1.01 * lim)] if thin or hair else []) + [(every, 0.0)]:
        done = _again(gmsh, geometry, volume, cut, tol, lim)
        # (a tolerance that joined nothing new did nothing: a part that is tilted more than it covers)
        if done and (tol == 0.0 or thin or done["joined"] - before):
            near = {_pair(g, s) for g in thin for s in thin[g]} | (done["joined"] - before if tol else set())
            done["closed"] = sorted(near - {_pair(g, s) for g in deep for s in deep[g]})
            done["deep"], done["lim"] = [(s, g, v, volume[s]) for g in deep for s, v in deep[g].items()], lim
            return _vols(gmsh), done
    _fresh(gmsh, geometry)                                       # the kernel could not do it: as it was, and say so
    _imprint(gmsh, _vols(gmsh))
    return _vols(gmsh), {"failed": True}


def _fresh(gmsh, geometry):
    from .mesher import _build
    name = gmsh.model.getCurrent()
    gmsh.model.remove()
    gmsh.model.add(name)
    _build(gmsh, geometry)
    return _vols(gmsh)


def _again(gmsh, geometry, volume, cut, tol, lim):
    """Read the file once more, take the shared space out of the larger parts, imprint with a tolerance. Returns None if
    that spoils a part, else {"now": {body of the file: its bodies now}, "joined": pairs of bodies of the file}."""
    occ = gmsh.model.occ
    keep = {v: v for v in _fresh(gmsh, geometry)}                # body: the body of the file it is (a part of)
    if set(keep) != set(volume):
        return None
    for big in sorted(cut, key=lambda v: -volume[v]):
        name = gmsh.model.getEntityName(3, big)
        out, _m = occ.cut([(3, big)], [(3, s) for s in cut[big]], removeObject=True, removeTool=False)
        occ.synchronize()
        del keep[big]
        for _d, t in out:
            keep[int(t)] = big
            if name:
                gmsh.model.setEntityName(3, int(t), name)
    vols = sorted(keep)
    was = {v: (_volume(gmsh, v), _surface(gmsh, v)) for v in vols}
    of = _imprint(gmsh, vols, tol)
    if sorted(of) != _vols(gmsh) or sorted(vs[0] for vs in of.values()) != vols or any(len(vs) > 1 for vs in of.values()):
        return None
    for t, (v,) in of.items():
        if abs(_volume(gmsh, t) - was[v][0]) > 1.1 * tol * was[v][1] + 1e-6 * was[v][0]:
            return None
    now = {}
    for t, (v,) in sorted(of.items()):
        now.setdefault(keep[v], []).append(t)
    back = {t: v for v, ts in now.items() for t in ts}
    return {"now": now, "joined": {_pair(back[a], back[b]) for a, b in _joined(gmsh, _vols(gmsh)) if back[a] != back[b]}}


def _more(n, one, many):
    return [one if n == 1 else many.format(n=n)] if n > 0 else []


def remarks(gmsh, vols, names, done) -> list:
    """What the user must know about the joints, in sentences. vols, names: the bodies as the window lists them; done: from
    join() (None: the parts were not looked at)."""
    if done is None or len(vols) < 2:
        return []
    if done.get("stl"):
        return [f"The {done['stl']} bodies of this STL file are not joined: no force or heat passes from one to the other. To "
                "join parts, export them as STEP."]
    name, now, say = dict(zip(vols, names)), done.get("now", {}), []

    def who(v):
        return f"'{name.get((now.get(v) or [v])[0], f'Body {v}')}'"
    near = [f"{who(a)} and {who(b)}" for a, b in done.get("closed", [])]
    off = f"less than {done.get('lim', CLOSE):.2g} mm off, rounding in the CAD file"
    if len(near) == 1:
        say.append(f"{near[0]} do not meet exactly ({off}). They were joined.")
    elif near:
        say.append(f"{len(near)} pairs of parts do not meet exactly ({off}). They were joined: {'; '.join(near[:MOST])}"
                   + ("; ..." if len(near) > MOST else "."))
    deep = done.get("deep", [])
    for s, g, v, own in deep[:MOST]:
        if not now.get(g):
            say.append(f"The file holds {who(s)} twice in the same place. It is used once.")
        elif v > 0.999 * own:
            say.append(f"{who(s)} lies inside {who(g)}, which has no hole for it. Its space was taken out of {who(g)}, and the "
                       "two are joined.")
        else:
            say.append(f"{who(s)} and {who(g)} lie in each other ({v:{',.0f' if v >= 100 else '.3g'}} mm³). {who(s)} keeps that space, and the two are "
                       "joined. The squeeze of a press fit is not calculated.")
    say += _more(len(deep) - MOST, "One more pair of parts lies in each other: the smaller part keeps the space.",
                 "{n} more pairs of parts lie in each other: the smaller part keeps the space.")
    if done.get("failed"):
        say.append("Some parts lie in each other or do not meet exactly, and this could not be repaired. Check the faces "
                   "between the parts in the CAD program.")
    return say + _open(gmsh, vols, name)


def _open(gmsh, vols, name) -> list:
    """The parts that are not joined to the rest, and the gaps between parts that hang together elsewhere."""
    box, joined = _boxes(gmsh, 3, vols), _joined(gmsh, vols)
    group = {v: {v} for v in vols}
    for a, b in joined:
        both = group[a] | group[b]
        for v in both:
            group[v] = both
    groups = sorted({id(g): sorted(g) for g in group.values()}.values(), key=lambda g: (-sum(_volume(gmsh, v) for v in g), g))
    end, say = time.time() + PATIENCE, []
    for g in groups[1:][:MOST]:
        best, other, me, sure = np.inf, None, g[0], True
        for low, a, b in sorted((_apart(box[a], box[b]), a, b) for a in g for b in vols if b not in g):
            if low >= best:
                break
            d, _mid, done = _gap(gmsh, a, b, end)
            sure &= done
            if d < best:
                best, other, me = d, b, a
        who = f"'{name[me]}'" + (f" (with {len(g) - 1} part{'s' if len(g) > 2 else ''} joined to it)" if len(g) > 1 else "")
        say.append(who + (f" is not joined to the other parts: the gap to '{name[other]}' is {'' if sure else 'at most '}{best:.2g} mm."
                          if best > 1e-6 else f" touches '{name[other]}' only along an edge or at a point. That is no joint."))
    say += _more(len(groups) - 1 - MOST, "One more part is not joined to the others.",
                 "{n} more parts are not joined to the others.")
    if say:
        say.append("No force or heat passes through a gap, except through a contact that you set. To join parts, let their "
                   "faces touch in the CAD program.")
    near = []
    for g in groups:
        for low, a, b in sorted((_apart(box[a], box[b]), a, b) for k, a in enumerate(g) for b in g[k + 1:]
                                if _pair(a, b) not in joined):
            if low > NEAR or time.time() > end:
                break
            d, mid, _done = _gap(gmsh, a, b, end)
            if 1e-6 < d <= NEAR and not _between(gmsh, a, b, mid, joined):
                near.append((d, a, b))
    near.sort()
    say += [f"'{name[a]}' and '{name[b]}' are {d:.2g} mm apart and not joined there." for d, a, b in near[:MOST]]
    return say + _more(len(near) - MOST, f"One more pair of parts is less than {NEAR:g} mm apart and not joined there.",
                       "{n} more pairs of parts are less than " + f"{NEAR:g} mm apart and not joined there.")


def face_props(gmsh) -> list:
    """What the CAD kernel knows about every face: [tag, kind ("Plane", "Cylinder" ...), area mm², centre, radius mm (0 =
    none), point on the axis or centre, axis]. In a display mesh a round face is about 1 % too small. [] for an STL."""
    occ, out = gmsh.model.occ, []
    if not occ.getEntities(2):
        return out
    for _d, f in gmsh.model.getEntities(2):
        try:
            kind = gmsh.model.getType(2, f)
            row = [int(f), kind, float(occ.getMass(2, f)), [float(x) for x in occ.getCenterOfMass(2, f)], 0.0, None, None]
            if kind in ("Cylinder", "Sphere", "Cone", "Torus"):
                x = [float(v) for v in gmsh.model.getEntityProperties(2, f)[1]]
                row[5] = x[:3]
                if kind == "Sphere":
                    row[4] = x[3]
                else:
                    row[4], row[6] = x[6], x[3:6]
            out.append(row)
        except Exception:  # noqa: BLE001 - a face the kernel cannot measure: the display mesh has to do
            continue
    return out
