"""Structured, wall-resolved mesh of a flat plate, written for OpenFOAM and SU2 alike (benchmarks B1 / B2).

Why: the application's own meshes (snappyHexMesh cubes for OpenFOAM, Gmsh tetrahedra for SU2) are different meshes
and neither resolves a boundary layer down to the wall. Laminar: SU2 on its own 0.05 mm tetrahedra gave a friction
that depended on its numerical dissipation by a factor of two (2026-12-08); turbulent: snappyHexMesh's layers covered
41 % of the plate with inverted cells (2026-12-09). The flat-plate benchmarks therefore run both solvers on ONE
structured grid - the way the NASA Turbulence Modeling Resource verifies codes - so what is compared is the two
solvers and their set-up (the application's own case and configuration writers: flowstudio.gas.write_esi_case,
solverstudio.modules.cfd.su2.write_cfg_gas), not two meshes.

Grid: a channel one cell thick (z), frictionless sides; x from -x_up (supersonic inlet) over a frictionless run-up to
the leading edge at x = 0 and along the plate to x = L (outlet); y from the floor to H (outlet). Cells cluster at the
leading edge (x) and at the wall (y), geometric growth. Coordinates in mm here, written in metres.

The OpenFOAM mesh goes into <case>/esi_case/constant/polyMesh; flowstudio.foam.Job then skips its meshing steps (a
case that brings its own polyMesh is run on it). The SU2 mesh has the same points and hexahedra (NDIME= 3).
"""
from __future__ import annotations

import math
import os

import numpy as np

# logical faces of the channel; the study gives each its patch name (bc<i> or "walls")
FACES = ("inlet", "outlet", "top", "runup", "plate", "back", "front")


def geometric(n: int, length: float, first: float) -> np.ndarray:
    """n + 1 coordinates from 0 to length, first spacing `first`, constant growth ratio (solved)."""
    if n < 1 or length <= 0 or first <= 0:
        raise ValueError("geometric spacing: n >= 1, positive length and first spacing")
    if abs(first * n - length) < 1e-12 * length:
        return np.linspace(0.0, length, n + 1)

    def total(r):
        return first * n if abs(r - 1.0) < 1e-12 else first * (r ** n - 1.0) / (r - 1.0)
    lo, hi = (1.0, 2.0) if first * n < length else (1e-6, 1.0)
    while total(hi) < length:
        hi *= 1.5
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if total(mid) < length:
            lo = mid
        else:
            hi = mid
    r = 0.5 * (lo + hi)
    d = first * r ** np.arange(n)
    x = np.concatenate([[0.0], np.cumsum(d)])
    x *= length / x[-1]
    return x


def growth(x: np.ndarray) -> float:
    """Largest ratio of neighbouring spacings."""
    d = np.diff(x)
    return float(np.max(np.maximum(d[1:] / d[:-1], d[:-1] / d[1:]))) if len(d) > 1 else 1.0


class Grid:
    """x (mm, from -x_up to L), y (mm, 0 .. H), thickness W (mm)."""

    def __init__(self, L, H, W, x_up, n_up, nx, ny, dx_le, y1):
        self.L, self.H, self.W, self.x_up = float(L), float(H), float(W), float(x_up)
        plate = geometric(int(nx), self.L, float(dx_le))
        up = -geometric(int(n_up), self.x_up, float(dx_le))[::-1] if n_up else np.zeros(1)
        self.x = np.concatenate([up[:-1], plate])
        self.y = geometric(int(ny), self.H, float(y1))
        self.i_le = len(up) - 1                       # x index of the leading edge
        self.nx, self.ny = len(self.x) - 1, len(self.y) - 1

    @property
    def n_cells(self):
        return self.nx * self.ny

    def describe(self):
        return (f"structured {self.nx} x {self.ny} x 1 = {self.n_cells:,} cells ({self.nx - self.i_le} along the "
                f"plate, {self.i_le} on the run-up), first cell {self.y[1] * 1e3:.3g} um high, wall-normal growth "
                f"{growth(self.y):.3f}, streamwise growth {growth(self.x[self.i_le:]):.3f}")

    # ------------------------------------------------------------------------------------------------ topology
    def _pid(self, i, j, k):
        return i + (self.nx + 1) * (j + (self.ny + 1) * k)

    def points(self):
        X, Y = np.meshgrid(self.x, self.y)               # [j, i]
        P = []
        for z in (0.0, self.W):
            P.append(np.column_stack([X.ravel(), Y.ravel(), np.full(X.size, z)]))
        return np.vstack(P) * 1e-3                       # metres; index i + (nx+1) (j + (ny+1) k)

    def cells(self):
        """Hexahedra in VTK / SU2 order (k = 0 face counter-clockwise seen from +z, then k = 1)."""
        i, j = np.meshgrid(np.arange(self.nx), np.arange(self.ny))
        i, j = i.ravel(), j.ravel()                      # cell id = i + nx j
        p = self._pid
        return np.column_stack([p(i, j, 0), p(i + 1, j, 0), p(i + 1, j + 1, 0), p(i, j + 1, 0),
                                p(i, j, 1), p(i + 1, j, 1), p(i + 1, j + 1, 1), p(i, j + 1, 1)])

    def boundary_faces(self):
        """{logical face: (n, 4) point ids, outward normal by the right-hand rule; owner cell ids}."""
        p, nx, ny = self._pid, self.nx, self.ny
        out = {}
        j = np.arange(ny)
        out["inlet"] = (np.column_stack([p(0, j, 0), p(0, j, 1), p(0, j + 1, 1), p(0, j + 1, 0)]), 0 + nx * j)
        out["outlet"] = (np.column_stack([p(nx, j, 0), p(nx, j + 1, 0), p(nx, j + 1, 1), p(nx, j, 1)]),
                         nx - 1 + nx * j)
        i = np.arange(nx)
        out["top"] = (np.column_stack([p(i, ny, 0), p(i, ny, 1), p(i + 1, ny, 1), p(i + 1, ny, 0)]),
                      i + nx * (ny - 1))
        bottom = np.column_stack([p(i, 0, 0), p(i + 1, 0, 0), p(i + 1, 0, 1), p(i, 0, 1)])
        out["runup"] = (bottom[:self.i_le], i[:self.i_le])
        out["plate"] = (bottom[self.i_le:], i[self.i_le:])
        ii, jj = np.meshgrid(np.arange(nx), np.arange(ny))
        ii, jj = ii.ravel(), jj.ravel()
        out["back"] = (np.column_stack([p(ii, jj, 0), p(ii, jj + 1, 0), p(ii + 1, jj + 1, 0), p(ii + 1, jj, 0)]),
                       ii + nx * jj)
        out["front"] = (np.column_stack([p(ii, jj, 1), p(ii + 1, jj, 1), p(ii + 1, jj + 1, 1), p(ii, jj + 1, 1)]),
                        ii + nx * jj)
        return out

    # ------------------------------------------------------------------------------------------------ writers
    def write_foam(self, case_dir, names, walls=()):
        """constant/polyMesh of an OpenFOAM case. names: logical face -> patch name (several faces may share one);
        walls: patch names of type wall (the rest are type patch)."""
        from .case import _write
        nx, ny, p = self.nx, self.ny, self._pid
        d = os.path.join(case_dir, "constant", "polyMesh")
        os.makedirs(d, exist_ok=True)
        # internal faces, upper-triangular order: for each owner cell (i + nx j) its +x neighbour, then its +y one
        i, j = np.meshgrid(np.arange(nx), np.arange(ny))
        i, j = i.ravel(), j.ravel()
        own_x = (i < nx - 1)
        own_y = (j < ny - 1)
        fx = np.column_stack([p(i + 1, j, 0), p(i + 1, j + 1, 0), p(i + 1, j + 1, 1), p(i + 1, j, 1)])
        fy = np.column_stack([p(i, j + 1, 0), p(i, j + 1, 1), p(i + 1, j + 1, 1), p(i + 1, j + 1, 0)])
        c = i + nx * j
        faces, owner, neigh = [], [], []
        # per owner its x-face first (neighbour c + 1 < c + nx): sort by (owner, kind)
        cid = np.concatenate([c[own_x], c[own_y]])
        kind = np.concatenate([np.zeros(own_x.sum(), int), np.ones(own_y.sum(), int)])
        fl = np.vstack([fx[own_x], fy[own_y]])
        o = np.lexsort((kind, cid))
        f_int, o_int = fl[o], cid[o]
        n_int = np.where(kind[o] == 0, o_int + 1, o_int + nx)
        faces.append(f_int)
        owner.append(o_int)
        neigh.append(n_int)
        bnd = self.boundary_faces()
        patches = []
        start = len(f_int)
        by_name = {}
        for face in FACES:
            by_name.setdefault(names[face], []).append(face)
        for name, logical in by_name.items():
            f = np.vstack([bnd[k][0] for k in logical if len(bnd[k][0])])
            o = np.concatenate([bnd[k][1] for k in logical if len(bnd[k][0])])
            faces.append(f)
            owner.append(o)
            patches.append((name, start, len(f)))
            start += len(f)
        F = np.vstack(faces)
        O = np.concatenate(owner)
        N = np.concatenate(neigh)
        P = self.points()
        note = (f'note "nPoints:{len(P)}  nCells:{self.n_cells}  nFaces:{len(F)}  '
                f'nInternalFaces:{len(N)}";')
        _write(os.path.join(d, "points"), "vectorField", "points",
               f"{len(P)}\n(\n" + "\n".join(f"({a:.12g} {b:.12g} {z:.12g})" for a, b, z in P) + "\n)")
        _write(os.path.join(d, "faces"), "faceList", "faces",
               f"{len(F)}\n(\n" + "\n".join("4(%d %d %d %d)" % tuple(r) for r in F) + "\n)")
        _write(os.path.join(d, "owner"), "labelList", "owner",
               f"{len(O)}\n(\n" + "\n".join(str(int(v)) for v in O) + "\n)")
        _write(os.path.join(d, "neighbour"), "labelList", "neighbour",
               f"{len(N)}\n(\n" + "\n".join(str(int(v)) for v in N) + "\n)")
        # the header note (counts) is optional; put it in the owner file as OpenFOAM does
        with open(os.path.join(d, "owner"), encoding="ascii") as fh:
            txt = fh.read()
        with open(os.path.join(d, "owner"), "w", encoding="ascii", newline="\n") as fh:
            fh.write(txt.replace("    object      owner;", "    " + note + "\n    object      owner;", 1))
        ents = []
        for name, s, n in patches:
            typ = "wall" if name in walls else "patch"
            ents.append(f"    {name}\n    {{\n        type {typ};\n" + ("        inGroups (wall);\n" if typ == "wall"
                                                                         else "") +
                        f"        nFaces {n};\n        startFace {s};\n    }}")
        _write(os.path.join(d, "boundary"), "polyBoundaryMesh", "boundary",
               f"{len(patches)}\n(\n" + "\n".join(ents) + "\n)")
        return dict(points=len(P), cells=self.n_cells, faces=len(F), internal=len(N),
                    patches={n: c for n, _, c in patches})

    def write_su2(self, path, names, skip=()):
        """SU2 mesh (NDIME= 3, hexahedra, metres) with the same points and cells; one marker per patch name.
        skip: patch names not written as markers."""
        P = self.points()
        H = self.cells()
        bnd = self.boundary_faces()
        L = ["NDIME= 3", f"NELEM= {len(H)}"]
        L += [f"12 {a} {b} {c} {d} {e} {f} {g} {h} {k}" for k, (a, b, c, d, e, f, g, h) in enumerate(H)]
        L.append(f"NPOIN= {len(P)}")
        L += [f"{x:.15e} {y:.15e} {z:.15e} {k}" for k, (x, y, z) in enumerate(P)]
        groups = {}
        for face in FACES:
            if names[face] in skip or not len(bnd[face][0]):
                continue
            groups.setdefault(names[face], []).append(bnd[face][0])
        L.append(f"NMARK= {len(groups)}")
        for name, fs in groups.items():
            F = np.vstack(fs)
            L += [f"MARKER_TAG= {name}", f"MARKER_ELEMS= {len(F)}"]
            L += ["9 %d %d %d %d" % tuple(r) for r in F]
        with open(path, "w", encoding="ascii", newline="\n") as fh:
            fh.write("\n".join(L) + "\n")
        return {k: sum(len(f) for f in v) for k, v in groups.items()}

    # ------------------------------------------------------------------------------------------------ sampling
    def column(self, x_mm):
        """Cell column index i nearest to x (mm); cell centres x."""
        xc = 0.5 * (self.x[1:] + self.x[:-1])
        return int(np.argmin(np.abs(xc - x_mm))), xc


# ---------------------------------------------------------------------------------------------- the study
def make_step(path, L, H, W, x_up):
    """STEP of the channel: profile (-x_up, 0) (0, 0) (L, 0) (L, H) (-x_up, H) extruded by W (mm) - the floor is
    two faces, the run-up and the plate."""
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    pts = [occ.addPoint(x, y, 0) for x, y in ((-x_up, 0), (0, 0), (L, 0), (L, H), (-x_up, H))]
    ls = [occ.addLine(pts[k], pts[(k + 1) % len(pts)]) for k in range(len(pts))]
    occ.extrude([(2, occ.addPlaneSurface([occ.addCurveLoop(ls)]))], 0, 0, W)
    occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def plate_study(work, name, L, H, W, x_up, mach, p, T=288.15, mu=1.81e-5, Pr=0.71, turbulence="laminar",
                intensity=0.01, iters=20000):
    """A FlowStudio gas study of the channel (the plate is the only no-slip wall, 'walls'), its tessellation, and
    the logical face -> patch name map for Grid.write_foam / write_su2."""
    from . import model, pipeline, gas
    os.makedirs(work, exist_ok=True)
    step = os.path.join(work, name + ".step")
    make_step(step, L, H, W, x_up)
    st = model.Study(name=name, type="internal")
    st.geometry = model.Geometry(kind="file", path=step)
    st.gas = model.GasSettings(enabled=True, temperature=T, pressure=p, viscous=True, mu=mu, Pr=Pr)
    st.gas.turbulence, st.gas.turb_intensity = turbulence, intensity
    st.wall_resolved = True                            # gas.MAX_CO_WALL_RESOLVED
    a = gas.state(st)["a"]
    st.mesh.cell_size_mm = H / 8.0                     # only sizes the (unused) background block of the case files
    st.solve.max_iterations = int(iters)
    tess = pipeline.tessellate(st, work)
    f = tess.find_face
    st.boundaries = [model.Boundary("inlet_velocity", [f([-x_up, H / 2, W / 2])], mach * a, "Inlet"),
                     model.Boundary("outlet_supersonic", [f([L, H / 2, W / 2])], 0.0, "Outlet"),
                     model.Boundary("outlet_supersonic", [f([L / 2, H, W / 2])], 0.0, "Top"),
                     model.Boundary("slip_wall", [f([-x_up / 2, 0, W / 2])], 0.0, "Run-up"),
                     model.Boundary("slip_wall", [f([L / 2, H / 2, 0]), f([L / 2, H / 2, W])], 0.0, "Sides")]
    names = dict(inlet="bc0", outlet="bc1", top="bc2", runup="bc3", plate="walls", back="bc4", front="bc4")
    return st, tess, names


def prepare(st, tess, work, grid: Grid, names):
    """Write the application's case for the study (flowstudio.case.write_case: fields, boundary conditions,
    thermophysics, schemes, controls), put the structured mesh in as its polyMesh, and return the plan."""
    from . import case
    # the coarse tessellation serves as the surface: it only sizes the plan and gives face normals here (the STL
    # surface for snappyHexMesh would be 1/6 of the 0.1 mm thickness - millions of triangles for nothing)
    surf = tess
    pl = case.write_case(st, surf, os.path.join(work, "case"), 1)
    info = grid.write_foam(os.path.join(work, "case", "esi_case"), names, walls=("walls",))
    return surf, pl, info


def run_foam(st, work, log=print):
    """Run the case in <work>/case on the Windows-native OpenFOAM through the application's own Job (it skips the
    meshing steps because the case has its polyMesh). Returns (ok, message, job)."""
    import threading
    from . import foam
    inst = foam.native_install()
    if not inst:
        raise RuntimeError("OpenFOAM v2412 for Windows (solver pack) not found")
    done, res = threading.Event(), {}
    job = foam.Job(inst, work, 1, st.solve.max_iterations, goal_tol=st.solve.goal_tolerance,
                   on_done=lambda ok, m: (res.update(ok=ok, msg=m), done.set()))
    # kept: the turbulent plate's coarse run is mapped onto the full grid from <work>/native/esi
    # (tests/bench_gas_plate.py start_from_coarse); an application run removes it (foam.Job._native_fetch)
    job.keep_run_folder = True
    job.start()
    done.wait()
    log(f"OpenFOAM: {res}")
    return bool(res.get("ok")), res.get("msg", ""), job


# ---------------------------------------------------------------------------------------------- profiles
def momentum_thickness(y_m, rho, u, rho_inf, u_inf):
    """theta (m) = int (rho/rho_inf)(u/U_inf)(1 - u/U_inf) dy from the wall (y = 0, u = 0) to the top of the
    profile; the integrand is cut where u first reaches 0.995 U_inf and stays there (the outer flow then adds only
    its small departure from the free stream, which is not boundary layer)."""
    o = np.argsort(y_m)
    y, r, uu = np.concatenate([[0.0], y_m[o]]), np.concatenate([[rho[o][0]], rho[o]]), np.concatenate([[0.0], u[o]])
    f = (r / rho_inf) * (uu / u_inf) * (1.0 - uu / u_inf)
    edge = np.nonzero(uu >= 0.995 * u_inf)[0]
    k = int(edge[0]) + 1 if len(edge) else len(y)
    return float(np.trapezoid(f[:k], y[:k]))


def cf_vd2_theta(re_theta, mach, gamma=1.4, r=0.89, mu_ratio=1.0):
    """van Driest II with the Karman-Schoenherr incompressible law on Re_theta, adiabatic wall (T_w = T_aw), as on the
    NASA TMR 2DZPH page (docs/research_closeout_flow_fracture_battery.md 1.5):
        c_f,inc(Re) = 1 / (17.08 (log10 Re)^2 + 25.11 log10 Re + 6.012),  C_f = c_f,inc(Re_theta F_Rtheta) / F_c,
        F_c = (T_aw/T_inf - 1) / (asin A + asin B)^2, A = (2a^2 - b)/sqrt(b^2 + 4a^2), B = b/sqrt(b^2 + 4a^2),
        a = sqrt((T_aw/T_inf - 1) T_inf/T_w), b = T_aw/T_w - 1, T_aw = T_inf (1 + r (gamma - 1)/2 M^2);
    F_Rtheta = mu_inf / mu_w (= 1 for the constant viscosity of the gas model)."""
    taw = 1.0 + r * (gamma - 1.0) / 2.0 * mach ** 2
    tw = taw                                            # adiabatic
    a = math.sqrt((taw - 1.0) / tw)
    b = taw / tw - 1.0
    A = (2 * a * a - b) / math.sqrt(b * b + 4 * a * a)
    B = b / math.sqrt(b * b + 4 * a * a)
    fc = (taw - 1.0) / (math.asin(A) + math.asin(B)) ** 2
    lg = math.log10(float(re_theta) * mu_ratio)
    return 1.0 / (17.08 * lg * lg + 25.11 * lg + 6.012) / fc
