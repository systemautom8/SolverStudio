"""An OpenFOAM polyMesh (and cell zones) written straight from the rectilinear grid (grid.Grid): every active cell a
hexahedron, faces in OpenFOAM's order (internal faces by owner then neighbour, then the boundary faces patch by
patch), points in metres."""
from __future__ import annotations

import os

import numpy as np

HEADER = ('/*--------------------------------*- C++ -*----------------------------------*\\\n'
          '  SolverStudio electronics (written by modules/electronics/foam_mesh.py)\n'
          '\\*---------------------------------------------------------------------------*/\n'
          'FoamFile\n{{\n    version     2.0;\n    format      ascii;\n    class       {cls};\n'
          '    location    "{loc}";\n    object      {obj};\n}}\n\n')

# face corners (local hex nodes, VTK order) with the normal pointing OUT of the cell, per side code
SIDE_OUT = {0: (0, 4, 7, 3), 1: (1, 2, 6, 5), 2: (0, 1, 5, 4), 3: (3, 7, 6, 2), 4: (0, 3, 2, 1), 5: (4, 5, 6, 7)}


def header(cls, loc, obj):
    return HEADER.format(cls=cls, loc=loc, obj=obj)


def write(grid, folder, patch_of, scale=1e-3, zones=None):
    """Write constant/polyMesh in `folder` (the case's constant dir or a region's). patch_of(cells, sides) -> array of
    patch names for boundary faces (sides = outward side codes). zones: {name: cell index array} (cellZones).
    Returns {patch: number of faces}."""
    pm = os.path.join(folder, "polyMesh")
    os.makedirs(pm, exist_ok=True)
    nx, ny, nz = grid.shape
    E = len(grid.hexes)
    H = grid.hexes
    idx = grid._cell_index
    ijk = grid.ijk
    own, nei, fac = [], [], []
    for side in (1, 3, 5):                                   # internal faces: each once, from the cell on the - side
        ax = side // 2
        nb = ijk.copy()
        nb[:, ax] += 1
        lim = (nx, ny, nz)[ax]
        ok = nb[:, ax] < lim
        c = np.nonzero(ok)[0]
        n = np.full(len(c), -1)
        n_ = idx[nb[ok, 0], nb[ok, 1], nb[ok, 2]]
        both = n_ >= 0
        c, n = c[both], n_[both]
        own.append(c)
        nei.append(n)
        fac.append(H[c][:, list(SIDE_OUT[side])])
    own, nei, fac = np.concatenate(own), np.concatenate(nei), np.concatenate(fac)
    o = np.lexsort((nei, own))
    own, nei, fac = own[o], nei[o], fac[o]
    ec, es = grid.exposed()
    names = np.asarray(patch_of(ec, es))
    bfaces, bown, patches = [], [], []
    for nm in dict.fromkeys(names.tolist()):
        sel = names == nm
        c, s = ec[sel], es[sel]
        order = np.lexsort((s, c))
        c, s = c[order], s[order]
        f = np.array([H[ci][list(SIDE_OUT[int(si)])] for ci, si in zip(c, s)], np.int64).reshape(-1, 4)
        patches.append((nm, len(c)))
        bfaces.append(f)
        bown.append(c)
    allf = np.concatenate([fac] + bfaces) if bfaces else fac
    allo = np.concatenate([own] + bown) if bown else own
    P = grid.nodes * scale
    with open(os.path.join(pm, "points"), "w") as fh:
        fh.write(header("vectorField", "constant/polyMesh", "points"))
        fh.write(f"{len(P)}\n(\n" + "".join(f"({p[0]:.12g} {p[1]:.12g} {p[2]:.12g})\n" for p in P) + ")\n")
    with open(os.path.join(pm, "faces"), "w") as fh:
        fh.write(header("faceList", "constant/polyMesh", "faces"))
        fh.write(f"{len(allf)}\n(\n" + "".join(f"4({f[0]} {f[1]} {f[2]} {f[3]})\n" for f in allf) + ")\n")
    note = f"note \"nPoints:{len(P)} nCells:{E} nFaces:{len(allf)} nInternalFaces:{len(own)}\";"
    with open(os.path.join(pm, "owner"), "w") as fh:
        fh.write(header("labelList", "constant/polyMesh", "owner").replace("    object", f"    {note}\n    object"))
        fh.write(f"{len(allo)}\n(\n" + "\n".join(str(int(x)) for x in allo) + "\n)\n")
    with open(os.path.join(pm, "neighbour"), "w") as fh:
        fh.write(header("labelList", "constant/polyMesh", "neighbour").replace("    object", f"    {note}\n    object"))
        fh.write(f"{len(nei)}\n(\n" + "\n".join(str(int(x)) for x in nei) + "\n)\n")
    start = len(own)
    with open(os.path.join(pm, "boundary"), "w") as fh:
        fh.write(header("polyBoundaryMesh", "constant/polyMesh", "boundary"))
        fh.write(f"{len(patches)}\n(\n")
        for nm, n in patches:
            typ = "empty" if nm == "frontAndBack" else ("patch" if nm.startswith("open") else "wall")
            fh.write(f"    {nm}\n    {{\n        type {typ};\n        nFaces {n};\n        startFace {start};\n    }}\n")
            start += n
        fh.write(")\n")
    if zones:
        with open(os.path.join(pm, "cellZones"), "w") as fh:
            fh.write(header("regIOobject", "constant/polyMesh", "cellZones"))
            fh.write(f"{len(zones)}\n(\n")
            for nm, cells in zones.items():
                cells = np.asarray(cells, np.int64)
                fh.write(f"{nm}\n{{\n    type cellZone;\ncellLabels List<label> {len(cells)}\n(\n" +
                         "\n".join(str(int(c)) for c in cells) + "\n)\n;\n}\n")
            fh.write(")\n")
    return dict(patches)
