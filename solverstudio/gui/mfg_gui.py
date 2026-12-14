"""Manufacturing study in the structural workspace (close-out item C5): the Process panel, the tree text and the results
text / graphs. The study itself: modules/manufacturing/process.py."""
from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QCheckBox, QComboBox, QLabel, QLineEdit, QListWidget, QListWidgetItem

from impactstudio.gui.panels import Panel, dspin
from ..modules.manufacturing import process as mp

HELP = {
    "casting": "The casting body is poured at the pour temperature into the mould bodies (every other body, at the mould "
               "temperature, with their own material - pick a mould material below or give each body its own). The "
               "latent heat comes from the casting material's melting data. Interface coefficient 0 = perfect contact; "
               "otherwise the casting-mould interfaces carry q = h (T_casting - T_mould) (sand 800-1300, permanent "
               "mould 1000-4000 W/m²K). Thermal Loads on the mould's outside (convection to the room, or a held "
               "temperature); faces without a load are insulated.",
    "welding": "A Goldak double-ellipsoid heat source (net power = arc efficiency x voltage x current) moves along the "
               "path at the travel speed: a = half width, b = depth, cf / cr = front / rear length, ff + fr = 2 "
               "(b = 0: uniform through the thickness - a thin plate). Melting uses the material's melting data. "
               "Probes give thermal cycles; the fusion zone is where the peak reached the liquidus. Keep the elements "
               "near the path smaller than half the source size (Mesh).",
    "am": "The part is built in layers on the build plate along the build direction: each layer's elements join the "
          "model at their time (layer number x time per layer) at the deposition temperature; the plate is there from "
          "the start. Thermal Loads: hold the plate's bottom or cool it by convection.",
}


def _pts_text(pts):
    return "; ".join(", ".join(f"{v:g}" for v in p) for p in (pts or []))


def _parse_pts(txt, what):
    out = []
    for chunk in (txt or "").replace("\n", ";").split(";"):
        if not chunk.strip():
            continue
        try:
            v = [float(x) for x in chunk.replace(" ", ",").split(",") if x.strip()]
        except ValueError:
            raise ValueError(f"{what}: write points as x, y, z; x, y, z (mm).") from None
        if len(v) != 3:
            raise ValueError(f"{what}: every point needs three numbers x, y, z (mm).")
        out.append(v)
    return out


class ProcessPanel(Panel):
    """Process, time, and the settings of the chosen process."""

    def __init__(self, ws):
        super().__init__("Manufacturing process", "graph", ws)
        st = ws.study
        c = mp.settings(st)
        g = self.group("Process")
        self.proc = QComboBox()
        for k, v in mp.PROCESSES.items():
            self.proc.addItem(v, k)
        self.proc.setCurrentIndex(max(self.proc.findData(c["process"]), 0))
        g.addRow("Process", self.proc)
        self.t_end = dspin(st.t_end, 1e-6, 1e8, 3, "s", 10)
        self.n_steps = dspin(st.n_steps, 1, 100000, 0, "", 10)
        self.t_init = dspin(st.t_init, -273, 5000, 2, "°C", 10)
        g.addRow("Process time", self.t_end)
        g.addRow("Time steps", self.n_steps)
        g.addRow("Initial temperature", self.t_init)
        tess = ws.tess
        # casting
        f = self.group("Casting")
        self.g_cast = f.parentWidget()
        self.cast = self._bodies(tess, mp.cast_bodies(st, tess) if tess is not None else [])
        f.addRow(QLabel("Casting bodies (the others are the mould):"))
        f.addRow(self.cast)
        self.t_pour = dspin(c["t_pour"], -273, 5000, 2, "°C", 10)
        self.t_mould = dspin(c["t_mould"], -273, 5000, 2, "°C", 10)
        f.addRow("Pour temperature", self.t_pour)
        f.addRow("Mould temperature", self.t_mould)
        self.mould = QComboBox()
        self.mould.addItem("(keep the mould bodies' materials)", "")
        for k in mp.MOULDS:
            self.mould.addItem(k, k)
        f.addRow("Mould material", self.mould)
        self.ihtc = dspin(c["ihtc"], 0, 1e8, 1, "W/m²K (0 = perfect contact)", 100)
        f.addRow("Interface coefficient", self.ihtc)
        # welding
        w = self.group("Welding heat source (Goldak double ellipsoid)")
        self.g_weld = w.parentWidget()
        self.power = dspin(c["power"], 0, 1e8, 1, "W", 100)
        self.speed = dspin(c["speed"], 0, 1e5, 3, "mm/s", 1)
        self.path = QLineEdit(_pts_text(c["path"]))
        self.path.setPlaceholderText("x, y, z; x, y, z  (mm)")
        self.ddir = QLineEdit(", ".join(f"{v:g}" for v in c["depth_dir"]))
        w.addRow("Net power", self.power)
        w.addRow("Travel speed", self.speed)
        w.addRow("Path points", self.path)
        w.addRow("Depth direction", self.ddir)
        self.sz = {k: dspin(float(c[k]), 0, 1e4, 3, "mm", 0.5) for k in ("a", "b", "cf", "cr")}
        for k, lab in (("a", "Half width a"), ("b", "Depth b (0 = through)"), ("cf", "Front length cf"),
                       ("cr", "Rear length cr")):
            w.addRow(lab, self.sz[k])
        self.ff = dspin(float(c["ff"]), 0, 2, 3, "", 0.1)
        w.addRow("Front fraction ff (fr = 2 - ff)", self.ff)
        self.t_w0 = dspin(float(c["t_weld0"]), 0, 1e8, 3, "s", 1)
        w.addRow("Source starts at", self.t_w0)
        # additive
        a = self.group("Additive manufacturing")
        self.g_am = a.parentWidget()
        self.plate = self._bodies(tess, mp.plate_bodies(st, tess) if tess is not None else [])
        a.addRow(QLabel("Build plate bodies:"))
        a.addRow(self.plate)
        self.layer = dspin(c["layer"], 1e-4, 1e4, 4, "mm", 0.1)
        self.layer_t = dspin(c["layer_time"], 1e-6, 1e8, 3, "s", 1)
        self.t_dep = dspin(c["t_dep"], -273, 5000, 2, "°C", 10)
        self.bdir = QLineEdit(", ".join(f"{v:g}" for v in c["build_dir"]))
        a.addRow("Layer thickness", self.layer)
        a.addRow("Time per layer", self.layer_t)
        a.addRow("Deposition temperature", self.t_dep)
        a.addRow("Build direction", self.bdir)
        r = self.group("Residual stress and distortion")
        self.g_mech = r.parentWidget()
        self.mech = QCheckBox("Solve residual stress and distortion (thermo-elastic-plastic; needs Fixtures)")
        self.mech.setChecked(bool(c["mech"]))
        self.mech_steps = dspin(int(c["mech_steps"]), 2, 2000, 0, "load steps", 10)
        r.addRow(self.mech)
        r.addRow("Load steps (temperature frames)", self.mech_steps)
        p = self.group("Probes (cooling curves / thermal cycles)")
        self.probes = QLineEdit(_pts_text(c["probes"]))
        self.probes.setPlaceholderText("x, y, z; x, y, z  (mm)")
        p.addRow("Points", self.probes)
        self.help = QLabel()
        self.help.setWordWrap(True)
        self.body.addWidget(self.help)
        self.proc.currentIndexChanged.connect(self._show)
        self._show()

    def _bodies(self, tess, chosen):
        lw = QListWidget()
        lw.setMaximumHeight(110)
        if tess is not None:
            for t_, n_ in zip(tess.bodies, tess.body_names):
                it = QListWidgetItem(f"{n_} (body {t_})")
                it.setData(Qt.UserRole, int(t_))
                it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
                it.setCheckState(Qt.Checked if int(t_) in set(chosen) else Qt.Unchecked)
                lw.addItem(it)
        return lw

    @staticmethod
    def _checked(lw):
        return [int(lw.item(i).data(Qt.UserRole)) for i in range(lw.count())
                if lw.item(i).checkState() == Qt.Checked]

    def _show(self):
        k = self.proc.currentData()
        self.g_cast.setVisible(k == "casting")
        self.g_weld.setVisible(k == "welding")
        self.g_am.setVisible(k == "am")
        self.g_mech.setVisible(k in ("welding", "am"))
        self.help.setText(f"<span style='color:#555'>{HELP.get(k, '')}</span>")

    def apply(self):
        ws = self.main
        st = ws.study
        k = self.proc.currentData()
        c = dict(st.mfg or {})
        c["process"] = k
        c["probes"] = _parse_pts(self.probes.text(), "Probes")
        if k == "casting":
            cb = self._checked(self.cast)
            if self.cast.count() and not cb:
                raise ValueError("Tick the casting body (or bodies).")
            if self.t_pour.value() <= self.t_mould.value():
                raise ValueError("The pour temperature must be above the mould temperature.")
            c.update(cast_bodies=cb or None, t_pour=self.t_pour.value(), t_mould=self.t_mould.value(),
                     ihtc=self.ihtc.value())
            if self.mould.currentData():
                bm = dict(st.body_materials or {})
                for i in range(self.cast.count()):
                    b = int(self.cast.item(i).data(Qt.UserRole))
                    if b not in cb:
                        bm[str(b)] = dict(mp.MOULDS[self.mould.currentData()])
                st.body_materials = bm
        elif k == "welding":
            path = _parse_pts(self.path.text(), "Path")
            if len(path) < 2:
                raise ValueError("The weld path needs at least two points (x, y, z; x, y, z).")
            dd = _parse_pts(self.ddir.text(), "Depth direction")
            if len(dd) != 1 or np.linalg.norm(dd[0]) < 1e-12:
                raise ValueError("Depth direction: one direction x, y, z (e.g. 0, 0, -1).")
            if min(self.sz["a"].value(), self.sz["cf"].value(), self.sz["cr"].value()) <= 0:
                raise ValueError("The heat source's width and lengths must be positive.")
            if self.power.value() <= 0 or self.speed.value() <= 0:
                raise ValueError("The net power and the travel speed must be positive.")
            c.update(power=self.power.value(), speed=self.speed.value(), path=path, depth_dir=dd[0],
                     t_weld0=self.t_w0.value(), ff=self.ff.value(), fr=2.0 - self.ff.value(),
                     **{kk: self.sz[kk].value() for kk in self.sz})
        else:
            bd = _parse_pts(self.bdir.text(), "Build direction")
            if len(bd) != 1 or np.linalg.norm(bd[0]) < 1e-12:
                raise ValueError("Build direction: one direction x, y, z (e.g. 0, 0, 1).")
            pb = self._checked(self.plate)
            if self.plate.count() and not pb:
                raise ValueError("Tick the build plate body.")
            c.update(plate_bodies=pb or None, layer=self.layer.value(), layer_time=self.layer_t.value(),
                     t_dep=self.t_dep.value(), build_dir=bd[0])
        c["mech"] = bool(self.mech.isChecked()) and k in ("welding", "am")
        c["mech_steps"] = int(self.mech_steps.value())
        if c["mech"] and c["mech_steps"] > int(self.n_steps.value()):
            raise ValueError("The residual-stress load steps cannot be more than the time steps.")
        st.t_end, st.n_steps, st.t_init = self.t_end.value(), int(self.n_steps.value()), self.t_init.value()
        st.transient = True
        st.mfg = c


def summary(st) -> str:
    return mp.summary(st)


def text(ws) -> str:
    """Per solver: the process's main numbers (results panel)."""
    lines = []
    for r in ws.results:
        m = r.mfg or {}
        bits = []
        if m.get("process") == "casting":
            if "t_total" in m:
                bits.append(f"solidified in {m['t_total']:.4g} s; last to freeze at ("
                            + ", ".join(f"{v:.3g}" for v in m["last_xyz"]) + ") mm (shrinkage risk)")
            else:
                bits.append(f"{m.get('still_liquid', 0) * 100:.1f} % of the casting still (partly) liquid at the end - "
                            "solve for longer to get the solidification time")
        elif m.get("process") == "welding":
            bits.append(f"peak temperature {m.get('Tmax', float('nan')):.5g} °C")
            if "fz_width" in m:
                bits.append(f"fusion zone {m['fz_width']:.3g} mm wide, {m['fz_depth']:.3g} mm deep (peak above the "
                            f"liquidus {m['t_liquidus']:g} °C)")
            else:
                bits.append("no melting (the peak stayed below the liquidus)")
        elif m.get("process") == "am" and r.temp is not None:
            bits.append(f"temperature at the end {float(np.min(r.temp)):.4g} - {float(np.max(r.temp)):.4g} °C")
        if m.get("mech_solver") and r.disp is not None:
            bits.append(f"residual stress ({m['mech_solver']}): von Mises up to {float(np.max(r.vm)):.4g} MPa, "
                        f"distortion up to {float(np.linalg.norm(r.disp, axis=1).max()):.4g} mm")
        lines.append(f"<b>{r.solver.split(' ')[0]}</b>: " + "; ".join(bits))
    return "<br>".join(lines)


def curves(ws):
    """[(title, unit, [(solver, x, y)], logy, xlabel)]: cooling curves / thermal cycles at the probes."""
    out = []
    rs = [r for r in ws.results if r.mfg and np.size(r.mfg.get("probe_T", []))]
    if not rs:
        return out
    pts = rs[0].mfg.get("probe_xyz", [])
    for i, p in enumerate(pts):
        out.append((f"Temperature at P{i + 1} ({', '.join(f'{v:g}' for v in p)} mm)", "°C",
                    [(r.solver.split(" ")[0], r.mfg["probe_t"], np.asarray(r.mfg["probe_T"])[:, i]) for r in rs
                     if i < np.shape(r.mfg["probe_T"])[1]], False, "s"))
    return out
