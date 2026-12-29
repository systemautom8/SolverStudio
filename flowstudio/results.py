"""Read FlowStudio results: VTK from foamToVTK and postProcessing data.

foamToVTK writes legacy VTK in SI with CELL data; the incompressible solver's p is
kinematic (m^2/s^2), so pressures are multiplied by density here. Coordinates are
converted back to mm so results line up with the CAD and the picking tessellation.
"""
from __future__ import annotations

import glob
import json
import os
import re

import numpy as np

FIELDS = {   # key: (label, unit, source field, component or None)
    "p": ("Pressure (gauge)", "Pa", "p", None),
    "U": ("Velocity", "m/s", "U", "mag"),
    "Ux": ("Velocity X", "m/s", "U", 0),
    "Uy": ("Velocity Y", "m/s", "U", 1),
    "Uz": ("Velocity Z", "m/s", "U", 2),
    "p_total": ("Total pressure", "Pa", "p", "total"),
    "nut": ("Turbulent viscosity", "m²/s", "nut", None),
    "k": ("Turbulent kinetic energy", "m²/s²", "k", None),
    "Ma": ("Mach number", "", "Ma", None),
    "T": ("Temperature", "K", "T", None),
    "rho": ("Density", "kg/m³", "rho", None),
}


def surface_size(study) -> float:
    """Triangle size (mm) for the STL handed to snappyHexMesh: fine enough to keep curved
    faces round, independent of the volume mesh level. 0 for CAD files (caller decides)."""
    g = study.geometry
    d = g.dims or {}
    if g.kind == "cylinder":
        return max(min(float(d.get("r", 25)) / 10, float(d.get("h", 50)) / 40), 0.05)
    if g.kind == "sphere":
        return max(float(d.get("r", 25)) / 12, 0.05)
    if g.kind == "box":
        return max(min(float(d.get(k, 50)) for k in "xyz") / 6, 0.05)
    return 0.0


def by_time(files):
    """postProcessing/<name>/<time>/<file> paths in time order (then by name): sorted as text, a run's "500" came after
    its "1000" (review 2026-12-24)."""
    def key(f):
        t = os.path.basename(os.path.dirname(f))
        try:
            return (0, float(t), os.path.basename(f))
        except ValueError:
            return (-1, 0.0, f)                 # (not a time folder: before every time)
    return sorted(files, key=key)


def averaged(workdir):
    """{"iterations", "swing"} when the results of a run are averages over its last iterations (foam.GoalMonitor.swing)."""
    try:
        with open(os.path.join(workdir, "averaged.json"), encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def last_rows(workdir, path):
    """_last_numbers of a file of this run; where its results are averages, the last row is the average as well."""
    rows = _last_numbers(path)
    a = averaged(workdir) if rows else None
    if a:
        tail = [r for r in rows[-int(a["iterations"]):] if len(r) == len(rows[-1])]
        rows[-1] = [rows[-1][0]] + np.mean([r[1:] for r in tail], axis=0).tolist()
    return rows


def _last_numbers(path):
    """Rows of a postProcessing .dat file as lists of floats (vectors flattened)."""
    rows = []
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                nums = re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?|N/A", line)
                rows.append([float("nan") if x == "N/A" else float(x) for x in nums])
    except OSError:
        pass
    return rows


def _face_areas(pm):
    """Area vectors (mm2) of a patch's polygons, each split into triangles from its first corner."""
    f, P = np.asarray(pm.faces), np.asarray(pm.points, float)
    out, i = [], 0
    while i < len(f):
        c = P[f[i + 1:i + 1 + f[i]]]
        out.append(0.5 * np.cross(c[1:-1] - c[0], c[2:] - c[0]).sum(0))
        i += f[i] + 1
    return np.array(out).reshape(-1, 3)


class Results:
    def __init__(self, workdir: str, study):
        import pyvista as pv
        self.workdir, self.study = workdir, study
        note = os.path.join(workdir, "unsettled.txt")          # foam.UNSETTLED: the run ended at its iteration limit
        self.unsettled = open(note, encoding="utf-8").read().strip() if os.path.exists(note) else ""
        self.rho = study.fluid_obj().density
        self.gas = None
        if getattr(study, "gas", None) is not None and study.gas.enabled:
            from . import gas as _gas
            self.gas = _gas.state(study)
            self.rho = self.gas["rho"]                # reference (free-stream / inlet) density
        vtk = [f for f in glob.glob(os.path.join(workdir, "VTK", "*.vtk"))]
        if not vtk:
            raise FileNotFoundError("No results (VTK folder is empty) - run the study first.")
        vtk.sort(key=lambda f: float(re.search(r"_([0-9.eE+-]+)\.vtk$", f).group(1)))
        self.internal_file = vtk[-1]
        self.time = re.search(r"_([0-9.eE+-]+)\.vtk$", vtk[-1]).group(1)
        m = pv.read(self.internal_file)
        self.mesh = self._prep(m)
        self.patches = {}
        for d in glob.glob(os.path.join(workdir, "VTK", "*", "")):
            name = os.path.basename(os.path.dirname(d))
            fs = sorted(glob.glob(os.path.join(d, f"{name}_*.vtk")))
            if fs:
                self.patches[name] = self._prep(pv.read(fs[-1]))
        self.n_cells = self.mesh.n_cells
        try:   # OpenFOAM's own count (foamToVTK splits polyhedra, so the VTK count is higher)
            with open(os.path.join(workdir, "log.check"), errors="replace") as fh:
                m = re.search(r"^\s*cells:\s+(\d+)", fh.read(), re.M)
            if m:
                self.n_cells = int(m.group(1))
        except OSError:
            pass
        self.residuals = self._residuals()
        self.iterations = int(self.residuals["Time"][-1]) if self.residuals.get("Time") is not None and len(
            self.residuals["Time"]) else 0

    def _prep(self, m):
        m = m.scale(1000.0)                          # m -> mm
        if self.gas:                                 # compressible: p is already absolute Pa
            g, Rg = self.gas["gamma"], self.gas["R"]
            if "U" in m.cell_data and "T" in m.cell_data:
                U = np.asarray(m.cell_data["U"])
                T = np.maximum(np.asarray(m.cell_data["T"]), 1e-9)
                Ma = np.linalg.norm(U, axis=1) / np.sqrt(g * Rg * T)
                m.cell_data["Ma"] = Ma
                if "p" in m.cell_data:
                    m.cell_data["p_total"] = np.asarray(m.cell_data["p"]) * (1 + 0.5 * (g - 1) * Ma ** 2) ** (g / (g - 1))
            return m
        if "p" in m.cell_data:
            m.cell_data["p"] = np.asarray(m.cell_data["p"]) * self.rho
        if "U" in m.cell_data and "p" in m.cell_data:
            U = np.asarray(m.cell_data["U"])
            m.cell_data["p_total"] = m.cell_data["p"] + 0.5 * self.rho * (U ** 2).sum(1)
        return m

    # ------------------------------------------------------------------ fields
    def values(self, key, mesh=None):
        mesh = self.mesh if mesh is None else mesh
        _, _, src, comp = FIELDS[key]
        if comp == "total":
            src = "p_total"
            comp = None
        if src not in mesh.cell_data:
            return None
        a = np.asarray(mesh.cell_data[src])
        if comp == "mag":
            return np.linalg.norm(a, axis=1)
        if isinstance(comp, int):
            return a[:, comp]
        return a

    def label(self, key):
        """(label, unit) of a field; the pressure of a compressible gas is absolute."""
        lab, unit, _, _ = FIELDS[key]
        if self.gas and key == "p":
            lab = "Pressure (absolute)"
        return lab, unit

    def available(self):
        return [k for k in FIELDS if self.values(k) is not None]

    def range(self, key):
        v = self.values(key)
        return (float(np.nanmin(v)), float(np.nanmax(v))) if v is not None and len(v) else (0.0, 1.0)

    def section(self, point, normal):
        return self.mesh.slice(normal=normal, origin=point)

    def section_average(self, key, point, normal):
        """Area-weighted average of a field over the cross-section through point (mm), SI value."""
        s = self.section(point, normal).compute_cell_sizes(length=False, volume=False)
        v = self.values(key, s)
        a = np.asarray(s.cell_data["Area"])
        return float((v * a).sum() / a.sum())

    def probe(self, src, point_mm):
        """Value of a field at a point of the fluid (mm), None outside. The result files hold the solver's values at the
        corners of the cells too, with those of the walls (speed 0): the value is taken between them. Until 2026-12-25 it was
        that of the whole cell around the point: in a pipe the speed at half the radius came out 5.3 % and 3.6 % too low at
        mesh levels 2 and 4 (tests/bench_flow_results.py, pipe)."""
        cid = self.mesh.find_containing_cell(point_mm)
        if cid < 0:
            return None
        whole = np.asarray(self.mesh.cell_data[src])[cid]
        if src == "Ma" and self.gas and "T" in self.mesh.point_data:
            T = max(float(self.probe("T", point_mm)), 1e-9)
            return float(np.linalg.norm(self.probe("U", point_mm))) / float(np.sqrt(self.gas["gamma"] * self.gas["R"] * T))
        if src not in ("U", "p", "T") or src not in self.mesh.point_data or "U" not in self.mesh.point_data:
            return whole
        import vtk
        cell, near = self.mesh.GetCell(int(cid)), [0.0] * 3
        n = cell.GetNumberOfPoints()
        w, ids = [0.0] * n, [cell.GetPointId(i) for i in range(n)]
        cell.EvaluatePosition([float(x) for x in point_mm], near, vtk.reference(0), [0.0] * 3, vtk.reference(0.0), w)
        if "nut" in self.mesh.cell_data and not np.abs(np.asarray(self.mesh.point_data["U"])[ids]).sum(1).all():
            return whole                    # wall functions: the speed does not fall evenly to 0 in the cell at the wall
        v = np.tensordot(np.asarray(w), np.asarray(self.mesh.point_data[src], float)[ids], axes=1)
        return v * self.rho if src == "p" and not self.gas else v

    # ------------------------------------------------------------------ trajectories
    def point_mesh(self):
        if getattr(self, "_pm", None) is None:
            self._pm = self.mesh.cell_data_to_point_data()
        return self._pm

    def seeds(self, n=60, plan=None):
        """Seed points: on the inlets (internal flow) or a rake upstream of the part (external)."""
        st = self.study
        if st.type == "internal":
            pts = []
            for i, b in enumerate(st.boundaries):
                if b.kind.startswith("inlet") and f"bc{i}" in self.patches:
                    pts.append(np.asarray(self.patches[f"bc{i}"].cell_centers().points))
            pts = np.vstack(pts) if pts else np.zeros((0, 3))
            if len(pts) > n:
                pts = pts[np.linspace(0, len(pts) - 1, n).astype(int)]
            # nudge the seeds just inside the fluid
            c = np.asarray(self.mesh.center)
            return pts + (c - pts) * 0.01
        # the part: its faces with friction and its Ideal ones (a part with Ideal faces only had no trajectories, 2026-12-25)
        part = [np.array(m.bounds).reshape(3, 2) for k, m in self.patches.items() if k not in ("inlet", "outlet", "farfield")]
        if not part:
            return np.zeros((0, 3))
        lo, hi = np.min([b[:, 0] for b in part], axis=0), np.max([b[:, 1] for b in part], axis=0)
        d = np.asarray(st.external.direction, float)
        ax = int(np.argmax(np.abs(d)))
        others = [i for i in range(3) if i != ax]
        k = int(np.sqrt(n))
        g = np.zeros((k * k, 3))
        a = np.linspace(lo[others[0]] - 0.25 * (hi - lo)[others[0]], hi[others[0]] + 0.25 * (hi - lo)[others[0]], k)
        b = np.linspace(lo[others[1]] - 0.25 * (hi - lo)[others[1]], hi[others[1]] + 0.25 * (hi - lo)[others[1]], k)
        A, B = np.meshgrid(a, b)
        g[:, others[0]], g[:, others[1]] = A.ravel(), B.ravel()
        span = (hi - lo)[ax]
        g[:, ax] = (lo[ax] - 0.6 * span) if d[ax] > 0 else (hi[ax] + 0.6 * span)
        return g

    def streamlines(self, seeds):
        import pyvista as pv
        if not len(seeds):
            return None
        pm = self.point_mesh()
        L = float(np.linalg.norm(np.ptp(np.array(pm.bounds).reshape(3, 2), axis=1)))
        sl = pm.streamlines_from_source(pv.PolyData(np.asarray(seeds, float)), vectors="U",
                                        integration_direction="forward", max_length=3 * L,
                                        initial_step_length=0.5, max_steps=20000)
        if sl.n_points == 0:
            return None
        sl.cell_data.clear()
        return sl

    # ------------------------------------------------------------------ goals
    def _dat(self, name):
        fs = by_time(glob.glob(os.path.join(self.workdir, "postProcessing", name, "*", "*.dat")))
        return last_rows(self.workdir, fs[-1]) if fs else []

    def flow_rate(self, patch):
        rows = self._dat(f"flow_{patch}")
        return rows[-1][1] if rows else float("nan")

    def patch_pressure(self, patch):
        rows = self._dat(f"avg_{patch}")
        return rows[-1][1] * (1.0 if self.gas else self.rho) if rows else float("nan")

    def patch_average(self, patch, key):
        """Area-weighted average of a field over a boundary patch (from the patch VTK)."""
        pm = self.patches.get(patch)
        if pm is None:
            return float("nan")
        v = self.values(key, pm)
        if v is None or not len(v):
            return float("nan")
        a = np.asarray(pm.compute_cell_sizes(length=False, volume=False).cell_data["Area"])
        return float((v * a).sum() / a.sum())

    def flow_average(self, patch, key):
        """Average of a field over an opening, weighted with the flow through it: a total pressure is carried by the
        fluid, and an even average would count the slow edge of the stream as much as its fast middle."""
        pm = self.patches.get(patch)
        v = None if pm is None else self.values(key, pm)
        if v is None or "U" not in pm.cell_data or not len(v):
            return float("nan")
        q = np.einsum("ij,ij->i", np.asarray(pm.cell_data["U"], float), _face_areas(pm))
        return float((v * q).sum() / q.sum()) if abs(q.sum()) > 1e-12 * np.abs(q).sum() else float("nan")

    def patch_area(self, patch):
        """Area of a boundary patch in m2."""
        pm = self.patches.get(patch)
        return float("nan") if pm is None else float(np.linalg.norm(_face_areas(pm), axis=1).sum()) * 1e-6

    def drag_split(self):
        """(front, rear) pressure drag in N of a gas flow around a part: what pushes on the faces that meet the flow, and what
        the low pressure behind the part pulls (gas.facing_drag). None for a liquid or without the part's pressure."""
        from . import gas
        if not self.gas:
            return None
        d = gas.part_drag([m.scale(1e-3) for n, m in self.patches.items() if n not in ("inlet", "outlet", "farfield")],
                          self.study.external.direction, self.gas["p"])
        return None if d is None else d[:2]

    def total_loss(self, openings):
        """Total pressure (static + rho U^2 / 2) the fluid loses between the openings, Pa: what it carries in less what
        it carries out, per volume. The static pressure drop is not that where the openings differ in size: part of it
        only speeds the fluid up. nan without the fields of the openings (a table made from the histories alone)."""
        if not getattr(self, "patches", None):
            return float("nan")
        q = [self.flow_rate(p) for p in openings]
        inn = -sum(x for x in q if x < 0)
        return -sum(x * self.flow_average(p, "p_total") for x, p in zip(q, openings)) / inn if inn > 0 else float("nan")

    def balance(self):
        """Flow in against flow out and the force on the walls against the openings (balance.py); None without them."""
        from . import balance
        return balance.read(self.study, self.workdir)

    def forces(self, walls="forces_walls"):
        """Total (pressure + viscous) force on the no-slip walls ("forces_ideal": on the Ideal walls) in N, and its
        split, from the last iteration."""
        esi = by_time(glob.glob(os.path.join(self.workdir, "postProcessing", walls, "*", "force.dat")))
        if esi:                                   # OpenFOAM v2412: Time, total(3), pressure(3), viscous(3)
            rows = [r for r in last_rows(self.workdir, esi[-1]) if len(r) >= 10]
            if not rows:
                return None
            r = rows[-1]
            return {"total": np.array(r[1:4]), "pressure": np.array(r[4:7]), "viscous": np.array(r[7:10])}
        rows = self._dat(walls)
        if not rows:
            return None
        r = rows[-1]
        fp, fv = np.array(r[1:4]), np.array(r[4:7])
        return {"total": fp + fv, "pressure": fp, "viscous": fv}

    def _residuals_from_log(self):
        """Residual history from the solver log (v2412 run: no residuals.dat): the first 'Solving for X, Initial
        residual' of every iteration."""
        try:
            with open(os.path.join(self.workdir, "log.solve"), encoding="utf-8", errors="replace") as fh:
                lines = fh.readlines()
        except OSError:
            return {}
        t_re = re.compile(r"^Time = ([0-9.eE+-]+)s?\s*$")
        r_re = re.compile(r"Solving for (\w+), Initial residual = ([0-9.eE+-]+)")
        rows, cur, t = [], None, None
        for line in lines:
            m = t_re.match(line)
            if m:
                if cur:
                    rows.append((t, cur))
                t, cur = float(m.group(1)), {}
                continue
            if cur is None:
                continue
            m = r_re.search(line)
            if m and m.group(1) not in cur:
                cur[m.group(1)] = float(m.group(2))
        if cur:
            rows.append((t, cur))
        if not rows:
            return {}
        names = [k for k in rows[0][1]]
        rows = [(t, c) for t, c in rows if all(k in c for k in names)]
        out = {"Time": np.array([t for t, _ in rows])}
        for k in names:
            v = np.array([c[k] for _, c in rows])
            if np.any(v > 0):                         # explicit (diagonal) solves report 0: nothing to plot
                out[k] = v
        return out

    def _residuals(self):
        fs = by_time(glob.glob(os.path.join(self.workdir, "postProcessing", "residuals", "*", "residuals.dat")))
        if not fs:
            return self._residuals_from_log()
        with open(fs[-1], encoding="utf-8") as fh:
            head = [l for l in fh.readlines()[:3] if l.startswith("# Time")]
        names = head[0][1:].split() if head else []
        rows = [r for r in _last_numbers(fs[-1]) if len(r) == len(names)]
        if not rows:
            return {}
        a = np.array(rows)
        return {n: a[:, i] for i, n in enumerate(names)}

    def goal_notes(self, rows) -> list:
        """Sentences under the table: what its numbers mean and what they leave out, and the balances of the run."""
        from . import balance
        st, g = self.study, {n: v for n, v, _u in rows}
        out = []
        drop, loss = g.get("Pressure drop (inlets - outlets, static)"), g.get("Total pressure loss (inlets - outlets)")
        if drop is not None and loss is not None and abs(drop - loss) > 0.01 * max(abs(drop), abs(loss)):
            out.append("The pressure drop compares static pressures: it also changes where the fluid only speeds up or "
                       "slows down. The total pressure loss is what a pump has to make up for.")
        kinds = [b.kind for b in st.boundaries if b.kind != "slip_wall"]
        if st.type == "internal" and max(sum(k.startswith(s) for k in kinds) for s in ("inlet", "outlet")) > 1:
            out.append("With several inlets or outlets the pressure drop is the plain average over them: read the "
                       "pressure of each opening.")
        if not self.gas and any(b.kind == "slip_wall" and b.faces for b in st.boundaries):
            out.append("Drag and lift include the Ideal faces of the part." if st.type == "external" else
                       "The force on Ideal walls is listed apart: such a wall is often only a plane of symmetry.")
        return out + balance.lines(self.balance())

    def goal_table(self, plan=None):
        """[(name, value, unit)] in the order the GUI shows them."""
        st = self.study
        out = []
        labels = {f"bc{i}": (b.name or f"BC {i + 1}", b.kind) for i, b in enumerate(st.boundaries)}
        ps, inlets, outlets = {}, [], []
        for patch, (label, kind) in labels.items():
            if kind == "slip_wall":
                continue
            q = self.flow_rate(patch)
            p = self.patch_pressure(patch)
            ps[patch] = p
            (inlets if kind.startswith("inlet") else outlets).append(patch)
            # which way the fluid really goes: a static-pressure opening sucks or blows as the pressures decide, and the
            # table gave the amount only (until 2026-12-25)
            way = "in" if q < 0 else "out"
            if self.gas:                             # phi is the mass flux; pressures are absolute
                out.append((f"{label}: average static pressure", p, "Pa abs"))
                out.append((f"{label}: average total pressure", self.patch_average(patch, "p_total"), "Pa abs"))
                out.append((f"{label}: average temperature", self.patch_average(patch, "T"), "K"))
                out.append((f"{label}: mass flow", abs(q), f"kg/s {way}"))
                out.append((f"{label}: average Mach number", self.patch_average(patch, "Ma"), ""))
                continue
            out.append((f"{label}: average static pressure", p, "Pa"))
            out.append((f"{label}: volume flow", abs(q) * 60000.0, f"L/min {way}"))
            out.append((f"{label}: mass flow", abs(q) * self.rho, f"kg/s {way}"))
        if inlets and outlets:
            dp = np.mean([ps[i] for i in inlets]) - np.mean([ps[o] for o in outlets])
            out.insert(0, ("Pressure drop (inlets - outlets, static)", dp, "Pa"))
            loss = self.total_loss(list(ps))         # (a gas carries it per kg, a liquid per volume: both are the flux phi)
            if np.isfinite(loss):
                out.insert(1, ("Total pressure loss (inlets - outlets)", loss, "Pa"))
        # Ideal (frictionless) faces: their own force since 2026-12-25; before, the drag of a part left them out unsaid.
        # (Gas results made before that day have them among the walls.)
        f, fi = self.forces(), self.forces("forces_ideal")
        ideal = not self.gas and any(b.kind == "slip_wall" and b.faces for b in st.boundaries)
        part = " (without the Ideal faces)" if ideal and fi is None else ""
        if f is not None or (fi is not None and st.type == "external"):
            tot = np.sum([x["total"] for x in ((f, fi) if st.type == "external" else (f,)) if x is not None], axis=0)
            if st.type == "external":
                ext = st.external
                d = np.asarray(ext.direction, float)
                d /= np.linalg.norm(d)
                drag = float(np.dot(tot, d))
                out.insert(0, ("Drag force" + part, drag, "N"))
                lift_dir = np.asarray(ext.lift_direction, float)
                lift_dir = lift_dir - np.dot(lift_dir, d) * d
                if np.linalg.norm(lift_dir) > 0:
                    out.insert(1, ("Lift force" + part, float(np.dot(tot, lift_dir / np.linalg.norm(lift_dir))), "N"))
                if plan and plan.get("Aref_mm2"):
                    q = 0.5 * self.rho * ext.speed ** 2 * plan["Aref_mm2"] * 1e-6
                    # (with a typed area it was called "frontal area" too, until 2026-12-25)
                    area = "your reference area" if ext.ref_area_mm2 > 0 else "frontal area"
                    out.insert(1, (f"Drag coefficient Cd ({area}){part}", drag / q, ""))
                split = self.drag_split() if self.gas else None
                if split:                          # the front is computed well, the wake is not (gas_notes.run_notes)
                    out.insert(1, ("Drag of the faces that meet the flow", split[0], "N"))
                    out.insert(2, ("Drag of the faces behind", split[1], "N"))
            else:
                # (the pressure of a gas is absolute, and so is this force: what stands on the outside of the part is not in it)
                of = " (absolute pressure, outside air not subtracted)" if self.gas else ""
                out += [(f"Force on walls {a}{of}", float(v), "N") for a, v in zip("XYZ", tot)]
        if self.gas and f is not None and st.gas.viscous:
            out.append(("Friction force on walls", float(np.linalg.norm(f["viscous"])), "N"))
        if fi is not None and st.type == "internal":     # apart: an Ideal wall is often a symmetry plane, not the part
            out += [(f"Force on Ideal walls {a}", float(v), "N") for a, v in zip("XYZ", fi["total"])]
        return out
