"""The length unit of a CAD file, and the size of a part before it is loaded.

STEP and IGES files state their unit and the CAD kernel converts them to millimetres (tests/check_cad_units.py measures
it). STL and BREP files hold bare numbers: only the person who saved one knows whether 10 means millimetres or inches.
Read in the wrong unit a part is 25.4 or 1000 times too small or too large, and at the same force its stress is off by 645
or a million times. Until 2026-12-25 New Study read them as millimetres without a word."""
from __future__ import annotations

import os
import re
import struct
import tempfile

import numpy as np

UNITS = (("millimetres (mm)", 1.0), ("centimetres (cm)", 10.0), ("metres (m)", 1000.0), ("inches (in)", 25.4),
         ("feet (ft)", 304.8))
WITHOUT_UNIT = (".stl", ".brep", ".brp")
READS = (".step", ".stp", ".iges", ".igs") + WITHOUT_UNIT
SMALL, LARGE = 1.0, 10_000.0         # mm: a part smaller or larger than this was probably saved in another unit
READ = 24_000_000                    # bytes looked at in a large file (the window waits for it)
GAPS = (1e-4, 1e-3, 1e-2)            # mm: gaps closed between the edges of loose faces; a wider one is no rounding of the export


def clean(path) -> str:
    """A path as typed or pasted: Windows' "Copy as path" puts it in quotation marks."""
    return str(path).strip().strip('"').strip()


def problem(path) -> str:
    """Why this file cannot be a study's geometry, in words for the user ("" = it can)."""
    p = clean(path)
    if not p:
        return "Choose a CAD file."
    name, ext = os.path.basename(p), os.path.splitext(p)[1].lower()
    if ext in (".sldprt", ".sldasm", ".slddrw"):
        return ("SOLIDWORKS part and assembly files cannot be opened directly. In SOLIDWORKS use File > Save As and choose "
                "STEP AP214 (*.step), then open that STEP file here.")
    if not os.path.isfile(p):
        return f"This file does not exist: {p}" if os.path.splitext(p)[1] else f"This is not a file: {p}"
    if ext not in READS:
        return f"{name} cannot be read as geometry. Choose a STEP, IGES, BREP or STL file."
    if os.path.getsize(p) == 0:
        return f"{name} is empty (0 bytes). Export it again from the CAD program."
    return ""


def states_unit(path) -> bool:
    return os.path.splitext(str(path).strip())[1].lower() not in WITHOUT_UNIT


def stl_size(path):
    """(dx, dy, dz) of an STL file in its own numbers; None: not a readable STL. A file of more than READ bytes is
    sampled in pieces over its whole length."""
    try:
        n = os.path.getsize(path)
        with open(path, "rb") as fh:
            head = fh.read(84)
            if len(head) == 84 and n == 84 + 50 * struct.unpack("<I", head[80:84])[0] and n > 84:
                p = _binary(fh, (n - 84) // 50)
            elif head.lstrip()[:5].lower() == b"solid":
                p = _text(fh, n)
            else:
                return None
    except (OSError, ValueError, struct.error):
        return None
    p = p[np.isfinite(p).all(axis=1)] if p is not None and len(p) else None
    return None if p is None or not len(p) else tuple(float(v) for v in np.ptp(p.astype(float), axis=0))


def _pieces(total, piece, most):
    """Start positions of pieces spread evenly over `total`, together at most `most`."""
    if total <= most:
        return [(0, total)]
    k = max(most // piece, 2)
    return [(int(round(i * (total - piece) / (k - 1))), piece) for i in range(k)]


def _binary(fh, triangles):
    out = []
    for start, count in _pieces(triangles, 20_000, READ // 50):
        fh.seek(84 + 50 * start)
        raw = np.frombuffer(fh.read(50 * count), np.uint8).reshape(-1, 50)
        out.append(raw[:, 12:48].copy().view("<f4").reshape(-1, 3))
    return np.vstack(out)


def _text(fh, size):
    out = []
    for start, count in _pieces(size, 1_000_000, READ // 3):
        fh.seek(start)
        for x in re.findall(rb"vertex\s+(\S+)\s+(\S+)\s+(\S+)\s", fh.read(count), re.I):
            out.append([float(v) for v in x])
    return np.array(out, float).reshape(-1, 3)


def load(gmsh, path, scale=1.0):
    """Read the solids of a STEP, IGES or BREP file into the model, in millimetres (a BREP file states no unit: its own
    numbers; `scale` = mm per unit, only for the words and tolerances here). Returns sentences for the user about surfaces
    left out and faces joined.

    gmsh sets the wanted unit before its IGES reader exists, reports that as an error and stops: until 2026-12-25 no IGES
    file could be opened in any window. Millimetre is what that reader takes by itself."""
    iges = os.path.splitext(path)[1].lower() in (".igs", ".iges")
    gmsh.option.setString("Geometry.OCCTargetUnit", "" if iges else "MM")
    try:
        gmsh.model.occ.importShapes(path, highestDimOnly=False)      # (True drops surfaces next to a solid without a word;
                                                                     # the numbers of the solids' faces are the same)
    except Exception as e:  # noqa: BLE001 - gmsh's own error class is a plain Exception
        raise RuntimeError(f"{os.path.basename(path)} could not be read. The file is damaged, or its contents do not match "
                           "its ending. Export it again from the CAD program, best as STEP. "
                           f"({str(e).strip().rstrip('.').replace(path, os.path.basename(path))}.)") from e
    finally:
        gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
    gmsh.model.occ.synchronize()
    if not gmsh.model.getEntities(2):
        raise RuntimeError(f"{os.path.basename(path)} holds no faces, so there is no part in it"
                           + (" (only curves or points)." if gmsh.model.getEntities(0) else ".")
                           + " Export the part from the CAD program as a solid (STEP).")
    left = _only_parts(gmsh)
    said = [] if not left else [f"The file also holds {left} loose face{'s that belong' if left > 1 else ' that belongs'} to no "
                                f"solid. {'They were' if left > 1 else 'It was'} left out."]
    return said if gmsh.model.getEntities(3) else join_faces(gmsh, scale)


def _only_parts(gmsh):
    """Keep the solids with their faces, edges and corners (in a file without a solid the faces with theirs). Curves, points
    and surfaces that belong to none are construction geometry: removed. Returns the number of faces removed."""
    occ, faces = gmsh.model.occ, 0
    for dim in (2, 1, 0):
        above = gmsh.model.getEntities(dim + 1)
        if dim == 2 and not above:
            continue
        kept = {abs(t) for _d, t in gmsh.model.getBoundary(above, combined=False, oriented=False)} if above else set()
        extra = [(dim, t) for _d, t in gmsh.model.getEntities(dim) if t not in kept]
        if extra:
            occ.remove(extra, recursive=True)
            occ.synchronize()
            faces += len(extra) if dim == 2 else 0
    return faces


def merge_stl(gmsh, path, scale=1.0):
    """Read the triangles of an STL file into the model, in millimetres (`scale`: mm per unit of the file).

    gmsh takes a small binary file with a blank header (a block of 12 triangles, say) for an empty text file: such a file is
    given a header first, in a copy."""
    with open(path, "rb") as fh:
        head = fh.read(84)
        n = struct.unpack("<I", head[80:84])[0] if len(head) == 84 else -1
        binary = os.path.getsize(path) == 84 + 50 * n
        if binary and n == 0:
            raise RuntimeError(f"{os.path.basename(path)} holds no triangles, so there is no part in it.")
        copy = None
        if binary and not head[:80].strip(b" \0\t\r\n") and n < 256:
            f, copy = tempfile.mkstemp(".stl")
            with os.fdopen(f, "wb") as out:
                out.write(b"binary STL".ljust(80) + head[80:] + fh.read())
    try:
        gmsh.merge(copy or path)
    except Exception as e:  # noqa: BLE001 - gmsh's own error class is a plain Exception
        raise RuntimeError(f"{os.path.basename(path)} could not be read. The file is damaged, or it is no STL file. Export it "
                           f"again from the CAD program, best as STEP. ({str(e).strip().rstrip('.').replace(path, os.path.basename(path))}.)") from e
    finally:
        if copy:
            os.remove(copy)
    if abs(scale - 1.0) > 1e-12:                                    # (until 2026-12-13 an STL in metres or inches was not scaled)
        gmsh.model.mesh.affineTransform([scale, 0, 0, 0, 0, scale, 0, 0, 0, 0, scale, 0])


def join_faces(gmsh, scale=1.0):
    """Loose faces become solids. Many CAD programs write IGES as faces without a solid; until 2026-12-25 such a file was
    refused by the structural and impact windows ("no solid bodies").

    The faces are sewn along their edges and each closed shell becomes a body; a shell inside another one is its cavity.
    `scale`: mm per unit of the file (the model still has the file's numbers). Returns sentences for the user. Raises
    RuntimeError, with the place, when faces do not close a space (a part with a hole in its skin has no inside), and when
    bodies touch: loose faces do not tell which of the two a face belongs to, and one body with a wall inside came out."""
    occ = gmsh.model.occ
    loose = gmsh.model.getEntities(2)
    area = sum(occ.getMass(2, f) for _d, f in loose)
    has = f"The file holds {len(loose)} loose face{'s' if len(loose) > 1 else ''} and no solid"

    def middle(edge):
        x = gmsh.model.getBoundingBox(1, edge)
        return "(" + ", ".join(f"{(a + b) / 2 * scale:.4g}" for a, b in zip(x[:3], x[3:])) + ") mm"
    closed, open_, shared, used = [], [], [], GAPS[0]
    for used in GAPS:                # ([] = the whole model: given a list, gmsh heals each face by itself and joins nothing)
        occ.healShapes([], tolerance=used / scale, fixDegenerated=True, fixSmallEdges=False, fixSmallFaces=False,
                       sewFaces=True, makeSolids=False)
        occ.synchronize()
        closed, open_ = _shells(gmsh)
        if not open_:
            break
    shared = _twins(gmsh, 2.0 * used / scale)
    if open_:
        n = sum(len(e) for _f, e in open_)
        raise RuntimeError(f"{has}, and they do not close a space: {n} edge{'s belong' if n > 1 else ' belongs'} to one "
                           f"face only, for example at {middle(open_[0][1][0])}. Close the gap in the CAD program, or export "
                           "the part as a solid (STEP).")
    if shared:
        raise RuntimeError(f"{has}. More than two of them meet at one edge in {len(shared)} place{'s' if len(shared) > 1 else ''}, for "
                           f"example at {middle(shared[0])}: usually these are bodies that touch, and loose faces do not say "
                           "where one ends and the next begins. Export the bodies as solids (STEP).")
    bodies = []
    for faces in closed:
        bodies.append(occ.addVolume([occ.addSurfaceLoop(faces)]))
    occ.synchronize()
    holes = _cavities(gmsh, bodies)
    for body, inner in holes.items():
        occ.cut([(3, body)], [(3, i) for i in inner])
    occ.synchronize()
    skin = {abs(f) for _d, f in gmsh.model.getBoundary(gmsh.model.getEntities(3), combined=False, oriented=False)}
    left = [(2, f) for _d, f in gmsh.model.getEntities(2) if f not in skin]        # faces the kernel replaced by a copy
    if left:
        occ.remove(left, recursive=True)
        occ.synchronize()
    k, c = len(gmsh.model.getEntities(3)), sum(len(v) for v in holes.values())
    now = sum(occ.getMass(2, f) for _d, f in gmsh.model.getEntities(2))
    if abs(now / area - 1.0) > 1e-3:
        raise RuntimeError(f"{has}. Joining them changed their area by {(now / area - 1.0) * 100:+.2g} %, so the part would "
                           "not be the one drawn. Export it as a solid (STEP).")
    text = f"{has}. {'They were joined' if len(loose) > 1 else 'It was made'} into {'one solid body' if k == 1 else f'{k} solid bodies'}"
    text += f" with {c} closed cavit{'y' if c == 1 else 'ies'}" if c else ""
    text += f"; gaps of up to {used:g} mm between them were closed." if used > GAPS[0] else "."
    size = sum(occ.getMass(3, v) for _d, v in gmsh.model.getEntities(3)) * scale ** 3
    return [f"{text} Volume {size:.6g} mm³: compare it with the CAD program."]


def stl_solids(gmsh):
    """Triangles become solids: each closed surface of the STL is a body, one inside another its cavity. Call it after
    merge_stl. Returns sentences for the user; raises RuntimeError in plain words, with the place.

    Until 2026-12-25 all surfaces together were made one volume: a hole in the skin came out as a failure of the mesher,
    and of two parts in one file the second got no mesh, without a word."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    m = gmsh.model.mesh
    tags, xyz, _ = m.getNodes()
    order = np.argsort(tags)
    tags, pts = np.asarray(tags)[order], np.asarray(xyz, float).reshape(-1, 3)[order]

    def triangles(of=-1):
        types, _e, nodes = m.getElements(2, of)
        t = [np.asarray(n, np.int64).reshape(-1, 3) for k, n in zip(types, nodes) if k == 2]
        return np.concatenate(t) if t else np.zeros((0, 3), np.int64)
    tri = np.searchsorted(tags, triangles())
    if not len(tri):
        raise RuntimeError("The STL file holds no triangles.")
    edge = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    edges, which, count = np.unique(edge, axis=0, return_inverse=True, return_counts=True)

    def at(k):
        return "(" + ", ".join(f"{v:.4g}" for v in pts[edges[k]].mean(0)) + ") mm"
    n = int((count == 1).sum())
    if n:
        raise RuntimeError(f"The surface in the STL file is not closed: {n} edge{'s belong' if n > 1 else ' belongs'} to one "
                           f"triangle only, for example at {at(int(np.flatnonzero(count == 1)[0]))}. A part with a hole in its "
                           "skin has no inside. Export it as a solid (STEP), or repair the STL.")
    n = int((count > 2).sum())
    if n:
        raise RuntimeError(f"In the STL file more than two triangles meet at {n} edge{'s' if n > 1 else ''}, for example at "
                           f"{at(int(np.flatnonzero(count > 2)[0]))}: usually these are bodies that touch. Export the bodies "
                           "as solids (STEP).")
    which = which.reshape(-1).reshape(3, -1)                          # the three edges of each triangle
    k = np.arange(len(tri))
    link = coo_matrix((np.ones(3 * len(tri)), (np.tile(k, 3), len(tri) + which.ravel())), shape=(len(tri) + len(edges),) * 2)
    _n, lab = connected_components(link, directed=False)
    _u, lab = np.unique(lab[:len(tri)], return_inverse=True)          # closed surface of each triangle: 0, 1, 2 ...
    shells = [tri[lab == s] for s in range(lab.max() + 1)]

    def turns(p, t):
        """How often the surface goes round the point: 1 inside (or -1), 0 outside (the solid angles of its triangles)."""
        a, b, c = (pts[t[:, i]] - p for i in range(3))
        la, lb, lc = (np.linalg.norm(v, axis=1) for v in (a, b, c))
        up = np.einsum("ij,ij->i", a, np.cross(b, c))
        down = la * lb * lc + np.einsum("ij,ij->i", a, b) * lc + np.einsum("ij,ij->i", b, c) * la + np.einsum("ij,ij->i", c, a) * lb
        return abs(np.arctan2(up, down).sum() / (2.0 * np.pi))
    box = [(pts[t.ravel()].min(0), pts[t.ravel()].max(0)) for t in shells]
    around = [[o for o in range(len(shells)) if o != s and (box[o][0] < box[s][0]).all() and (box[o][1] > box[s][1]).all()
               and turns(pts[shells[s][0, 0]], shells[o]) > 0.5] for s in range(len(shells))]
    m.classifySurfaces(40 * np.pi / 180, True, True, np.pi)
    m.createGeometry()
    geo, mid = gmsh.model.geo, cKDTree(pts[tri].mean(1))
    faces = [[] for _s in shells]
    new = {int(t): i for i, t in enumerate(m.getNodes()[0])}
    where = np.asarray(m.getNodes()[1], float).reshape(-1, 3)
    for _d, f in gmsh.model.getEntities(2):
        first = where[[new[int(t)] for t in triangles(f)[0]]].mean(0)
        faces[lab[mid.query(first)[1]]].append(f)
    loop, holes = [geo.addSurfaceLoop(f) for f in faces], 0
    for s in range(len(shells)):
        if len(around[s]) % 2 == 0:
            inner = [i for i in range(len(shells)) if s in around[i] and len(around[i]) == len(around[s]) + 1]
            holes += len(inner)
            geo.addVolume([loop[s]] + [loop[i] for i in inner])
    geo.synchronize()
    k = len(shells) - holes
    if len(shells) == 1:
        return []
    return [f"The STL file holds {len(shells)} closed surfaces: {'one body' if k == 1 else f'{k} bodies'}"
            + (f" with {holes} closed cavit{'y' if holes == 1 else 'ies'}." if holes else ".")]


def remove_slivers(gmsh, notes, width=0.01):
    """Hair-thin faces (0.0009 mm strips left by a STEP export) are removed and the gap closed. Returns their number and
    adds to `notes` what was done, in words for the user (until 2026-12-25 it was only printed, and nobody saw it).

    The mesher must put nodes on every edge, so one such face makes a handful of micrometre elements, and the time step of
    an explicit solver, set by the smallest element, drops a thousandfold. The width is absolute (mm), so that the shown
    model and the mesh keep the same faces. On a part that is itself only micrometres thick such a face is real: there
    only faces below a thousandth of the part's smallest side are taken."""
    occ = gmsh.model.occ
    for _d, v in gmsh.model.getEntities(3):
        b = np.array(gmsh.model.getBoundingBox(3, v))
        width = min(width, 1e-3 * float((b[3:] - b[:3]).min()))

    def hair_thin():
        out = []
        for _d, f in gmsh.model.getEntities(2):
            rim = sum(occ.getMass(1, c) for c in gmsh.model.getAdjacencies(2, f)[1])
            if rim > 0 and 2.0 * occ.getMass(2, f) / rim < width:                   # width of a strip = 2 area / rim
                out.append(int(f))
        return out
    thin = hair_thin()
    if not thin:
        return 0
    vols = [t for _d, t in gmsh.model.getEntities(3)]
    before, names = sum(occ.getMass(3, v) for v in vols), [gmsh.model.getEntityName(3, v) for v in vols]
    try:
        occ.defeature(vols, thin)
        occ.synchronize()
    except Exception as e:  # noqa: BLE001 - the part stays as it was drawn
        print(f"Warning: could not remove {len(thin)} sliver face(s): {e}", flush=True)
    after = [t for _d, t in gmsh.model.getEntities(3)]
    if len(after) == len(vols):                                                     # the names of the parts stay
        for v, name in zip(after, names):
            if name:
                gmsh.model.setEntityName(3, v, name)
    # the kernel reports no error for a face it had to leave (the riser of a 0.005 mm step between two parallel faces: eight
    # faces before and after, and the study said "removed", found 2026-12-25): so they are counted again
    left = len(hair_thin())
    gone = max(len(thin) - left, 0)

    def what(n):
        return (f"{n} hair-thin face{'s' if n > 1 else ''} (narrower than {width:.2g} mm, usually left by the CAD export) "
                f"{'were' if n > 1 else 'was'} ")
    if gone:
        part = abs(sum(occ.getMass(3, v) for v in after) - before) / max(abs(before), 1e-300)
        print(f"Removed {gone} sliver face(s) narrower than {width} mm (volume change {part:.2g})", flush=True)
        notes.append(what(gone) + f"removed and the gap closed; the volume changed by {part * 100:.2g} %."
                     + (" That is more than such a repair should do: check the shape in the window." if part > 1e-3 else ""))
    if left:
        print(f"Warning: {left} sliver face(s) narrower than {width} mm could not be removed", flush=True)
        notes.append(what(left) + "found and could not be removed. If the mesh fails, repair the part in the CAD program.")
    return gone


def _shells(gmsh):
    """(closed shells as lists of faces, open shells as (faces, free edges)). An edge that one face uses twice (the seam of a
    cylinder) is closed; one without length (the pole of a sphere) counts as nothing."""
    occ, uses = gmsh.model.occ, {}
    for _d, f in gmsh.model.getEntities(2):
        for _e, c in gmsh.model.getBoundary([(2, f)], combined=False, oriented=False):
            uses.setdefault(abs(c), []).append(f)
    faces = [f for _d, f in gmsh.model.getEntities(2)]
    root = {f: f for f in faces}

    def top(f):
        while root[f] != f:
            root[f] = root[root[f]]
            f = root[f]
        return f
    for fs in uses.values():
        for f in fs[1:]:
            root[top(f)] = top(fs[0])
    shells = {}
    for f in faces:
        shells.setdefault(top(f), []).append(f)
    free = {}
    for c, fs in uses.items():
        if len(fs) == 1 and occ.getMass(1, c) > 1e-9:
            free.setdefault(top(fs[0]), []).append(c)
    return [s for r, s in shells.items() if r not in free], [(s, free[r]) for r, s in shells.items() if r in free]


def _twins(gmsh, tol):
    """One edge of each pair that lies in the same place. The kernel sews faces in pairs: where four meet (two bodies that
    touch along a whole face) it picks two pairs by chance, and one body with a slit through it came out, or two."""
    from scipy.spatial import cKDTree
    occ, tags, data = gmsh.model.occ, [], []
    for _d, c in gmsh.model.getEntities(1):
        size = occ.getMass(1, c)
        if size > 1e-9:
            tags.append(c)
            data.append([size, *occ.getCenterOfMass(1, c), *gmsh.model.getBoundingBox(1, c)])
    return [tags[i] for i, _j in sorted(cKDTree(np.array(data)).query_pairs(tol))] if data else []


def _cavities(gmsh, bodies):
    """{body: [bodies that are cavities in it]}: a shell that lies inside an odd number of others."""
    inside = {b: [] for b in bodies}
    box = {b: gmsh.model.getBoundingBox(3, b) for b in bodies}
    for b in bodies:
        _d, p = gmsh.model.getBoundary([(3, b)], combined=False, recursive=True, oriented=False)[0]
        x = gmsh.model.getValue(0, p, [])
        for o in bodies:
            if o != b and all(box[o][i] < box[b][i] and box[o][i + 3] > box[b][i + 3] for i in range(3)) \
                    and gmsh.model.isInside(3, o, list(x)):
                inside[b].append(o)
    out = {}
    for b, around in inside.items():
        if len(around) % 2:
            out.setdefault(max(around, key=lambda o: len(inside[o])), []).append(b)
    return out


def doubtful(size, scale) -> bool:
    """Would the part be implausibly small or large in this unit?"""
    big = max(size) * scale
    return not SMALL <= big <= LARGE


def length(mm) -> str:
    """A length in the unit people would use for it: "0.0100 mm", "254 mm", "12.7 m"."""
    return f"{mm / 1000:.4g} m" if mm >= LARGE else f"{mm:.4g} mm"


def size_text(size, scale) -> str:
    return " x ".join(f"{v * scale:.4g}" for v in size) + " mm"
