"""Manufacturing study in the structural workspace (close-out item C5): the Process panel, the tree text and the results
text / graphs. The study itself: modules/manufacturing/process.py (springback: springback.py)."""
from __future__ import annotations

import math
import threading

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QCheckBox, QComboBox, QLabel, QLineEdit, QListWidget, QListWidgetItem

from impactstudio.gui.panels import Panel, dspin
from ..modules.manufacturing import process as mp
from ..modules.structural.model import body_material as sm_body

# radiation as a convection coefficient: 0.8 x 5.670e-8 (T^4 - T0^4) / (T - T0), T0 = 293 K
# (tests/check_review_1224_mfg.py M29 works the numbers out again)
RADIATION = ("Heat lost by radiation is not in the model. Raise the convection coefficient of hot faces for it: with the room "
             "at 20 °C and a dark surface (emissivity 0.8) add 11 W/m²K at 200 °C, 33 at 500 °C, 121 at 1000 °C, 257 at "
             "1400 °C.")
HELP = {
    "casting": "The casting body is poured at the pour temperature into the mould bodies (every other body, at the mould "
               "temperature, with their own material - pick a mould material below or give each body its own). The "
               "latent heat comes from the casting material's melting data. Interface coefficient 0 = perfect contact; "
               "otherwise the casting-mould interfaces carry q = h (T_casting - T_mould) (sand 800-1300, permanent "
               "mould 1000-4000 W/m²K). Thermal Loads on the mould's outside (convection to the room, or a held "
               "temperature); faces without a load are insulated.<br><b>Not in the model:</b> flow in the melt, and the gap "
               "that opens as the metal shrinks (give a lower interface coefficient for it). " + RADIATION,
    "welding": "A Goldak double-ellipsoid heat source moves along the path at the travel speed: a = half width, b = depth, "
               "cf / cr = front / rear length, ff + fr = 2 (b = 0: uniform through the thickness - a thin plate). Net power "
               "= efficiency x voltage x current; usual efficiencies: TIG and plasma 0.6, MIG/MAG, stick and flux-cored "
               "0.8, submerged arc 1.0 (TWI). Source size: about the size of the real melt pool. Melting uses the "
               "material's melting data. Probes give thermal cycles; the fusion zone is where the peak reached the "
               "liquidus. The mesh is refined along the path by itself. Time steps are short and equal while the source moves "
               "and grow while the part cools: give a process time long enough for it to get cold.<br><b>Not in the "
               "model:</b> flow and boiling in "
               "the melt (temperatures inside it come out too high), and steel that hardens and swells as it cools. "
               + RADIATION,
    "am": "The part is built in layers on the build plate along the build direction: each layer's elements join the "
          "model at their time (layer number x time per layer) at the deposition temperature; the plate is there from "
          "the start. Deposition temperature: at or above the liquidus for metal laid molten. Thermal Loads: hold the "
          "plate's bottom or cool it by convection; a load on a face of the part starts when that face is built. The "
          "elements must not be larger than a layer; thin layers may be laid together (their thickness and time added up). "
          "Every layer gets the same number of time steps, and longer ones follow while the finished part cools; for "
          "stresses each layer is laid in a load step of its own."
          "<br><b>Not in the model:</b> the laser or arc itself (the heat of a layer is what it holds at the deposition "
          "temperature), heat lost from the top of a layer that is covered later, and cutting the part off its plate: the "
          "distortion is that of the part still on it. " + RADIATION,
    "springback": "A strip of a wide sheet (plane strain: no edge effects across the width) is bent in pure bending - "
                  "both ends turned until the bend angle between them is reached, the bend radius is length / angle - "
                  "and then released; it springs back. Material from Apply Material (E, Poisson's ratio, yield "
                  "stress) with the hardening modulus below (true stress = yield + H x plastic strain; 0 = perfectly "
                  "plastic). The model sets its own supports and its own mesh (structured, the elements through the "
                  "thickness below): no Fixtures, Thermal Loads or Mesh are needed. Applying this process makes the "
                  "study's part the strip (length x width x thickness). Solved by FEniCSx and CalculiX (finite-strain "
                  "plasticity); the results show the exact pure-bending answer of the same strip next to them.",
    "airbend": "A sheet is bent in a V-die by a punch (plane strain: a wide sheet, no edge effects), then the punch "
               "goes back and the sheet springs back. The tools are rigid: the die's shoulder radius and V angle, the "
               "punch's tip radius and angle; friction between the sheet and both tools. Hardening: true stress = a + b "
               "x (plastic strain)^n. Results: punch force over the stroke, the bend angle under load and after "
               "release, the springback, the bent sheet. Solved by CalculiX (implicit, contact elements) and "
               "OpenRadioss (explicit, rigid cylinder walls - the tools' flanks are not in that model, so keep the "
               "bend above the tools' angles); they agree within 2 % on the exact limit load, and within 5-8 % in force "
               "and about 2-3 deg in angle with hardening (verdict: forces 10 %, angles 2 %). No Fixtures, Loads or Mesh "
               "are needed: the process sets them. E and Poisson's ratio come from Apply Material. Applying this "
               "process makes the study's part the sheet (2 x half length by width by thickness): a CAD part is "
               "replaced by it.",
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
            self.proc.setItemData(self.proc.count() - 1, v, Qt.ToolTipRole)
        # the long process names do not widen the panel past its pane (the list shows them in full)
        self.proc.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.proc.setMinimumContentsLength(24)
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
        self.path_size = dspin(float(c["path_size"]), 0, 1e4, 3, "mm (0 = automatic)", 0.5)
        self.path_size.setToolTip("Element size along the weld path. Automatic: small enough for the largest temperature and "
                                  "the fusion zone. Larger elements make a long weld possible.")
        w.addRow("Elements along the path", self.path_size)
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
        # sheet-forming springback (springback.py)
        sbf = self.group("Springback: a strip of a wide sheet, pure bending")
        self.g_sb = sbf.parentWidget()
        self.sb = {"L": dspin(float(c["sb_L"]), 0.01, 1e5, 3, "mm", 10), "b": dspin(float(c["sb_b"]), 0.01, 1e4, 3, "mm", 1),
                   "t": dspin(float(c["sb_t"]), 0.001, 100, 4, "mm", 0.1),
                   "angle": dspin(float(c["sb_angle"]), 0, 180, 3, "°", 5),
                   "sy": dspin(float(c["sb_sy"]), 0, 1e5, 2, "MPa", 10),
                   "H": dspin(float(c["sb_H"]), 0, 1e7, 2, "MPa", 100),
                   "nt": dspin(int(c["sb_nt"]), 2, 16, 0, "", 1), "inc": dspin(int(c["sb_inc"]), 5, 2000, 0, "", 5),
                   "rel": dspin(int(c["sb_rel"]), 1, 200, 0, "", 1)}
        tips = {"sy": "0 = the yield stress of the material (Apply Material)",
                "H": "True stress = yield stress + H x plastic (logarithmic) strain; 0 = perfectly plastic",
                "nt": "The strip's own structured mesh: quadratic tetrahedra, this many through the thickness",
                "inc": "Equal steps of the bend for FEniCSx; CalculiX takes at least 400 (plasticity with large "
                       "rotation)", "rel": "Steps of the release (FEniCSx)"}
        for k, lab in (("L", "Strip length"), ("b", "Strip width"), ("t", "Thickness"), ("angle", "Bend angle"),
                       ("sy", "Yield stress (0: material)"), ("H", "Hardening modulus H"),
                       ("nt", "Elements in the thickness"), ("inc", "Bending increments"), ("rel", "Release increments")):
            sbf.addRow(lab, self.sb[k])
            if k in tips:
                self.sb[k].setToolTip(tips[k])
        mat = st.material or {}
        # two short lines of plain text, no wrapping (the group's last row; see the layout note at the end)
        self.sb_mat = QLabel(f"Material: {mat.get('name', '?')}\nE {mat.get('E', 0):g} GPa, Poisson's ratio "
                             f"{mat.get('nu', 0):g}, yield {mat.get('yield_mpa', 0) or 0:g} MPa")
        self.sb_mat.setTextFormat(Qt.PlainText)
        self.sb_mat.setStyleSheet("color:#555")
        sbf.addRow(self.sb_mat)
        # air bending in a V-die (airbend.py)
        from ..modules.manufacturing import airbend as abm
        ab = abm.settings(c)
        abf = self.group("Air bending: sheet, V-die and punch (plane strain)")
        self.g_ab = abf.parentWidget()
        self.ab = {"t": dspin(float(ab["t"]), 0.05, 50, 4, "mm", 0.1), "L": dspin(float(ab["L"]), 1, 5000, 2, "mm", 5),
                   "width": dspin(float(ab["width"]), 0.1, 1e4, 2, "mm", 5),
                   "W": dspin(float(ab["W"]), 1, 2000, 3, "mm", 1), "Rd": dspin(float(ab["Rd"]), 0.1, 200, 3, "mm", 0.5),
                   "Rp": dspin(float(ab["Rp"]), 0.1, 200, 3, "mm", 0.5),
                   "die_angle": dspin(float(ab["die_angle"]), 30, 170, 1, "°", 1),
                   "punch_angle": dspin(float(ab["punch_angle"]), 20, 170, 1, "°", 1),
                   "stroke": dspin(float(ab["stroke"]), 0.001, 500, 3, "mm", 0.1),
                   "mu": dspin(float(ab["mu"]), 0, 1, 3, "", 0.05),
                   "a": dspin(float(ab["jc"][0]), 1, 1e5, 2, "MPa", 10), "b": dspin(float(ab["jc"][1]), 0, 1e5, 2, "MPa", 10),
                   "n": dspin(float(ab["jc"][2]), 0.01, 1.5, 4, "", 0.05)}
        for k, lab in (("t", "Sheet thickness"), ("L", "Half length of the sheet"), ("width", "Sheet width"),
                       ("W", "Die opening (shoulder to shoulder)"), ("Rd", "Die shoulder radius"),
                       ("die_angle", "Die V angle"), ("Rp", "Punch tip radius"), ("punch_angle", "Punch angle"),
                       ("stroke", "Punch stroke"), ("mu", "Friction coefficient"), ("a", "Yield stress a"),
                       ("b", "Hardening b"), ("n", "Hardening exponent n")):
            abf.addRow(lab, self.ab[k])
        self.ab["a"].setToolTip("True stress = a + b x (plastic strain)^n")
        self.ab["stroke"].setToolTip("Punch travel after it touches the sheet. Keep the bend under load at least 5 deg "
                                     "above the tools' angles (no bottoming).")
        r = self.group("Residual stress and distortion")
        self.g_mech = r.parentWidget()
        self.mech = QCheckBox("Solve residual stress and distortion (thermo-elastic-plastic; needs Fixtures)")
        self.mech.setChecked(bool(c["mech"]))
        self.mech_steps = dspin(int(c["mech_steps"]), 2, 2000, 0, "load steps", 10)
        r.addRow(self.mech)
        r.addRow("Load steps (temperature frames)", self.mech_steps)
        # what strength the hot metal gets: until 2026-12-25 the room-temperature value up to melting, and only the README
        # said so
        from ..modules.manufacturing import hot
        used = {str(m.get("name", "?")): m for m in ([sm_body(st, b) for b in tess.bodies] if tess is not None else [mat])}
        self.mech_note = QLabel("<span style='color:#555'>" + "<br>".join(hot.words(m) for m in used.values())
                                + "<br>Stiffness, expansion, conductivity and specific heat stay the same at every "
                                "temperature. Metal that melts forgets its earlier hardening. The fixtures hold to the end: "
                                "taking the part out of its clamps is not in the model.</span>")
        self.mech_note.setWordWrap(True)
        r.addRow(self.mech_note)
        p = self.group("Probes (cooling curves / thermal cycles)")
        self.g_probes = p.parentWidget()
        self.g_proc = g
        self.probes = QLineEdit(_pts_text(c["probes"]))
        self.probes.setPlaceholderText("x, y, z; x, y, z  (mm)")
        p.addRow("Points", self.probes)
        self.help = QLabel()
        self.help.setWordWrap(True)
        self.body.addWidget(self.help)
        # top-aligned by a stretch, not by the layout's own alignment: an aligned layout is given its size hint, which
        # does not count the wrapped help text's height at the panel's actual width - the groups above it were then
        # squeezed below their own size (the springback group's last row was cut - real program, 2026-12-14)
        self.body.setAlignment(Qt.AlignmentFlag(0))
        self.body.addStretch(1)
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
        self.g_sb.setVisible(k == "springback")
        self.g_ab.setVisible(k == "airbend")
        forming = k in ("springback", "airbend")
        self.g_probes.setVisible(not forming)
        for wdg in (self.t_end, self.n_steps, self.t_init):          # (forming: no time - a forming step)
            self.g_proc.setRowVisible(wdg, not forming)
        self.help.setText(f"<span style='color:#555'>{HELP.get(k, '')}</span>")

    def apply(self):
        ws = self.main
        st = ws.study
        k = self.proc.currentData()
        c = dict(st.mfg or {})
        c["process"] = k
        if k not in ("springback", "airbend"):
            c["probes"] = _parse_pts(self.probes.text(), "Probes")
        if k == "springback":
            self._apply_springback(ws, st, c)
            st.mfg = c
            return
        if k == "airbend":
            v = {kk: w.value() for kk, w in self.ab.items()}
            c["airbend"] = {kk: v[kk] for kk in ("t", "L", "width", "W", "Rd", "Rp", "die_angle", "punch_angle",
                                                  "stroke", "mu")}
            c["airbend"]["jc"] = [v["a"], v["b"], v["n"]]
            old_mfg, st.mfg = st.mfg, c
            from ..modules.manufacturing import airbend as abm
            bad = abm.issues(st)
            if bad:
                st.mfg = old_mfg
                raise ValueError("\n".join(bad))
            geo = {"kind": "box", "path": "", "dims": {"x": 2 * v["L"], "y": v["width"], "z": v["t"]},
                   "scale_to_mm": 1.0}
            if ws.geometry != geo:                          # the study's part is the sheet (as the results show it)
                was_cad = ws.geometry.get("kind") == "file"
                ws.geometry = geo
                if st.fixtures or st.loads or st.connections:
                    st.fixtures, st.loads, st.connections = [], [], []
                    ws.statusBar().showMessage("Air bending: the part is now the sheet - fixtures, loads and "
                                               "connections of the old part were removed (the process sets them).", 15000)
                elif was_cad:                               # (said, not silent: review 2026-12-24)
                    ws.statusBar().showMessage(f"Air bending: the study's part is now the sheet ({2 * v['L']:g} x "
                                               f"{v['width']:g} x {v['t']:g} mm) - the CAD part is not used.", 15000)
                ws.tess = None
                threading.Thread(target=ws._load_geo, daemon=True).start()
            return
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
                     path_size=self.path_size.value(),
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


    def _apply_springback(self, ws, st, c):
        """Check the strip, store it, and make the study's part the strip (a box L x b x t, as the results show it)."""
        from ..modules.manufacturing import springback as sbm
        v = {k: w.value() for k, w in self.sb.items()}
        L, b, t, ang = v["L"], v["b"], v["t"], v["angle"]
        if min(L, b, t) <= 0:
            raise ValueError("Give the strip's length, width and thickness.")
        if L < 4 * t:
            raise ValueError("The strip must be at least 4 thicknesses long.")
        if not 0 < ang <= 150:
            raise ValueError("The bend angle must be between 0 and 150 degrees.")
        if L / math.radians(ang) < 2.5 * t:
            raise ValueError("The bend is too tight for this model: the bend radius (length / angle in radians) must "
                             "be at least 2.5 thicknesses - make the strip longer or the angle smaller.")
        if v["sy"] <= 0 and not float((st.material or {}).get("yield_mpa") or 0) > 0:
            raise ValueError("The material has no yield stress: give one here (Yield stress) or apply a metal.")
        nt = int(v["nt"])
        n_el = sbm.element_count(L, t, nt)
        if n_el > sbm.MAX_ELEMENTS:
            raise ValueError(f"About {n_el:,} elements: too many for this model (at most {sbm.MAX_ELEMENTS:,}) - fewer "
                             "elements through the thickness, or a shorter / thicker strip.")
        c.update(sb_L=L, sb_b=b, sb_t=t, sb_angle=ang, sb_sy=v["sy"], sb_H=v["H"], sb_nt=nt, sb_inc=int(v["inc"]),
                 sb_rel=int(v["rel"]))
        geo = {"kind": "box", "path": "", "dims": {"x": L, "y": b, "z": t}, "scale_to_mm": 1.0}
        if ws.geometry != geo:
            ws.geometry = geo
            if st.fixtures or st.loads or st.connections:
                st.fixtures, st.loads, st.connections = [], [], []
                ws.statusBar().showMessage("Springback: the part is now the strip - fixtures, loads and connections "
                                           "of the old part were removed (the process sets the strip's supports).",
                                           15000)
            ws.tess = None
            threading.Thread(target=ws._load_geo, daemon=True).start()


def summary(st) -> str:
    return mp.summary(st)


def springback_text(ws) -> str:
    """Springback: per solver the process's numbers; the exact pure-bending answer of the same strip and the classical
    closed form below them (information - the verdict is the two solvers')."""
    lines = []
    ex = None
    for r in ws.results:
        m = r.mfg or {}
        if m.get("exact") and ex is None:
            ex = m["exact"]
        bits = []
        if "M" in m:
            bits.append(f"bending moment {m['M']:.5g} N·mm per mm of width ({m['M_strip']:.5g} N·mm for the strip)")
        bits.append(f"bend radius under load {m.get('R_i', float('nan')):.5g} mm, angle after release "
                    f"{m.get('theta_f', float('nan')):.5g}° (springback {m.get('springback', float('nan')):.4g}°), "
                    f"R_i / R_f {m.get('ratio', float('nan')):.5g}")
        bits.append(f"residual stress {m.get('res_outer', float('nan')):.4g} MPa at the outer face, "
                    f"{m.get('res_inner', float('nan')):.4g} MPa at the inner face")
        lines.append(f"<b>{r.solver.split(' ')[0]}</b>: " + "; ".join(bits))
    if ex:
        cf = ex["closed"]
        lines.append(f"<b>Exact</b> (pure bending of this strip, finite-strain plasticity, 1-D through the thickness): "
                     f"moment {ex['M']:.5g} N·mm/mm, bend radius {ex['R_i']:.5g} mm, angle after release "
                     f"{ex['theta_f']:.5g}° (springback {ex['springback']:.4g}°), R_i / R_f {ex['ratio']:.5g}, residual "
                     f"stress {ex['res_outer']:.4g} / {ex['res_inner']:.4g} MPa (outer / inner)")
        lines.append(f"<span style='color:#555'>Classical closed form (small strain, E' = E / (1 - nu²), yield "
                     f"2 sigma_y / sqrt 3): moment {cf['M']:.5g} N·mm/mm, angle after release "
                     f"{ex['closed_theta_f']:.5g}°, R_i / R_f {cf['ratio']:.5g}, residual stress "
                     f"{cf['res_outer']:.4g} / {-cf['res_outer']:.4g} MPa. Sign: + tension along the strip.</span>")
    return "<br>".join(lines)


def airbend_text(ws) -> str:
    lines = []
    for r in ws.results:
        m = r.mfg or {}
        lines.append(f"<b>{r.solver}</b>: bend angle under load {m.get('angle_loaded', float('nan')):.2f}°, after "
                     f"release {m.get('angle_released', float('nan')):.2f}° (springback "
                     f"{m.get('springback', float('nan')):.2f}°); largest punch force {m.get('max_force', 0):.0f} N"
                     + (" - <b style='color:#c62828'>the sheet is bottoming: outside this model</b>"
                        if m.get("bottoming") else ""))
    return "<br>".join(lines)


def text(ws) -> str:
    """Per solver: the process's main numbers (results panel)."""
    if ws.results and (ws.results[0].mfg or {}).get("process") == "springback":
        return springback_text(ws)
    if ws.results and (ws.results[0].mfg or {}).get("process") == "airbend":
        return airbend_text(ws)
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
                own = m.get("t_liquidus_all") or [m["t_liquidus"]]
                wide = f"{m['fz_width']:.3g} mm wide"
                if m.get("fz_one_side"):            # the path runs along the model's edge
                    wide = (f"reaches {m['fz_width']:.3g} mm to one side of the path ({2 * m['fz_width']:.3g} mm wide if the "
                            "model is one half of the weld)")
                bits.append(f"fusion zone {wide}, {m['fz_depth']:.3g} mm deep (peak above "
                            + (f"the liquidus {own[0]:g} °C)" if len(own) == 1 else "each metal's own liquidus)"))
            else:
                bits.append("no melting (the peak stayed below the liquidus)")
        elif m.get("process") == "am" and r.temp is not None:
            bits.append(f"temperature at the end {float(np.min(r.temp)):.4g} - {float(np.max(r.temp)):.4g} °C")
        if m.get("mech_solver") and r.disp is not None:
            bits.append(f"residual stress ({m['mech_solver']}): von Mises up to {float(np.max(r.vm)):.4g} MPa, "
                        f"distortion up to {float(np.linalg.norm(r.disp, axis=1).max()):.4g} mm")
        lines.append(f"<b>{r.solver.split(' ')[0]}</b>: " + "; ".join(bits))
    said = next(((r.mfg or {}).get("said") for r in ws.results if (r.mfg or {}).get("said")), [])
    lines += [f"<span style='color:#555'>{s}</span>" for s in said]
    return "<br>".join(lines)


def curves(ws):
    """[(title, unit, [(solver, x, y)], logy, xlabel)]: cooling curves / thermal cycles at the probes; springback: the
    tangential stress through the thickness after release and under load, every solver and the exact answer."""
    out = []
    ab = [r for r in ws.results if (r.mfg or {}).get("process") == "airbend"]
    if ab:
        out.append(("Punch force over the stroke", "N", [(r.solver.split(" ")[0], np.asarray(r.mfg["stroke"]),
                                                          np.asarray(r.mfg["force"])) for r in ab], False, "mm"))
        return out
    sb = [r for r in ws.results if (r.mfg or {}).get("process") == "springback" and "res_profile" in r.mfg]
    if sb:
        ex = next((r.mfg["exact"] for r in sb if r.mfg.get("exact")), None)
        for key, title in (("res_profile", "Residual stress along the strip after release, through the thickness "
                                           "(mm from the outer face)"),
                           ("load_profile", "Stress along the strip under load, through the thickness (mm from the outer "
                                            "face)")):
            cv = [(r.solver.split(" ")[0], np.asarray(r.mfg["z_profile"]), np.asarray(r.mfg[key])) for r in sb
                  if key in r.mfg]
            if ex is not None:
                o = np.argsort(ex["z_profile"])
                cv.append(("exact", np.asarray(ex["z_profile"])[o], np.asarray(ex[key])[o]))
            if cv:
                out.append((title, "MPa", cv, False, "mm"))
        return out
    rs = [r for r in ws.results if r.mfg and np.size(r.mfg.get("probe_T", []))]
    if not rs:
        return out
    pts = rs[0].mfg.get("probe_xyz", [])
    for i, p in enumerate(pts):
        out.append((f"Temperature at P{i + 1} ({', '.join(f'{v:g}' for v in p)} mm)", "°C",
                    [(r.solver.split(" ")[0], r.mfg["probe_t"], np.asarray(r.mfg["probe_T"])[:, i]) for r in rs
                     if i < np.shape(r.mfg["probe_T"])[1]], False, "s"))
    return out
