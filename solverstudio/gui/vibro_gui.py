"""Vibro-acoustics in the structural workspace (close-out item C9): the Fluid and Plate panels, the tree texts and the
results text / graphs. The study itself: modules/structural/vibroacoustic.py."""
from __future__ import annotations

import threading

import numpy as np
from PySide6.QtWidgets import QCheckBox, QComboBox, QLabel, QListWidget, QListWidgetItem
from PySide6.QtCore import Qt

from impactstudio.gui.panels import Panel, dspin
from ..core import materials
from ..modules.structural import model as sm, vibroacoustic as va

FLUIDS = {"air": ("Air at 20 °C", 343.0, 1.204), "water": ("Water at 20 °C", 1481.0, 998.0),
          "seawater": ("Sea water (35 ‰, 10 °C)", 1490.0, 1027.0)}
LOADS = {"force": "Force amplitude on the structure (total, N)",
         "pressure": "Pressure amplitude on the structure (MPa, into the face)",
         "velocity": "Sound source: vibrating fluid face (normal velocity amplitude, m/s, into the fluid)"}
HELP = ("<span style='color:#555'>Bodies ticked as fluid carry the sound (air or water); every other body is "
        "elastic structure, and the faces they share are coupled both ways (the structure moves the fluid, the "
        "fluid's pressure loads the structure). A flat outer face of the fluid can carry a thin plate (Plate). "
        "Fluid faces are rigid walls unless they are Open (p = 0), Anechoic (plane waves absorbed) or Open space "
        "(outgoing spherical waves - the outer face of a fluid sphere around a radiating model). Coupled modes are "
        "computed for closed cavities (no anechoic / open-space face). Keep 6 elements per wavelength c / f "
        "(the automatic mesh size does).</span>")


def fixture_kinds():
    return tuple(sm.FIXTURES)


class VibroPanel(Panel):
    """Fluid, its bodies, the open-space sphere, coupled modes, the frequency sweep, the probes and the directivity
    ring of a vibro-acoustic study."""

    def __init__(self, ws):
        super().__init__("Fluid and sound (vibro-acoustics)", "velocity", ws)
        st = ws.study
        c = va.settings(st)
        f = self.group("Fluid")
        self.preset = QComboBox()
        self.preset.addItem("(values below)", "")
        for k, (lab, _c, _r) in FLUIDS.items():
            self.preset.addItem(lab, k)
        self.preset.currentIndexChanged.connect(self._preset)
        f.addRow("Preset", self.preset)
        self.c = dspin(st.sound_speed, 1, 1e5, 2, "m/s", 1)
        self.rho = dspin(st.fluid_density, 1e-4, 1e5, 4, "kg/m³", 0.1)
        f.addRow("Speed of sound", self.c)
        f.addRow("Density", self.rho)
        b = self.group("Fluid bodies (the others are structure)")
        self.bodies = QListWidget()
        self.bodies.setMaximumHeight(120)
        tess = ws.tess
        chosen = set(va.fluid_bodies(st, tess)) if tess is not None else set()
        if tess is not None:
            for t_, n_ in zip(tess.bodies, tess.body_names):
                it = QListWidgetItem(f"{n_} (body {t_})")
                it.setData(Qt.UserRole, int(t_))
                it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
                it.setCheckState(Qt.Checked if int(t_) in chosen else Qt.Unchecked)
                self.bodies.addItem(it)
        b.addRow(self.bodies)
        enc = ws.geometry.get("enclose") or {}
        self.enclose = QCheckBox("Make a fluid sphere around the model (open space: radiation into air / water)")
        self.enclose.setChecked(bool(enc))
        self.enc_r = dspin(float(enc.get("radius", 0.0) or 0.0), 0, 1e7, 2, "mm (0 = automatic)", 10)
        b.addRow(self.enclose)
        b.addRow("Sphere radius", self.enc_r)
        m = self.group("Coupled modes (closed cavity)")
        self.modes_on = QCheckBox("Compute the coupled natural frequencies")
        self.modes_on.setChecked(bool(c["modes"]))
        self.n = dspin(st.n_modes, 1, 100, 0, "", 1)
        m.addRow(self.modes_on)
        m.addRow("Number of modes", self.n)
        g = self.group("Frequency sweep (with loads or sound sources)")
        self.f0 = dspin(st.f_start, 0.01, 1e7, 2, "Hz", 10)
        self.f1 = dspin(st.f_end, 0.01, 1e7, 2, "Hz", 10)
        self.nf = dspin(st.n_freq, 1, 400, 0, "", 1)
        self.zeta = dspin(st.harm_zeta * 100.0, 0, 50, 3, "%", 0.5)
        g.addRow("Start", self.f0)
        g.addRow("End", self.f1)
        g.addRow("Number of frequencies", self.nf)
        g.addRow("Structural damping ratio", self.zeta)
        h = self.group("Probes (mm)")
        self.pr = [dspin(x, -1e7, 1e7, 3, "mm", 1) for x in st.probe]
        for lab_, w in zip(("Microphone X", "Microphone Y", "Microphone Z"), self.pr):
            h.addRow(lab_, w)
        self.u_auto = QCheckBox("Structure response point: automatic (plate centre / the point farthest from the "
                                "fixtures)")
        self.u_auto.setChecked(not st.dyn_probe)
        h.addRow(self.u_auto)
        self.up = [dspin(x, -1e7, 1e7, 3, "mm", 1) for x in (st.dyn_probe or [0.0, 0.0, 0.0])]
        for lab_, w in zip(("Response point X", "Response point Y", "Response point Z"), self.up):
            h.addRow(lab_, w)
        d = self.group("Directivity ring (sound pressure around the source)")
        self.dr = dspin(float(c["dir_radius"] or 0.0), 0, 1e7, 2, "mm (0 = none)", 10)
        d.addRow("Radius", self.dr)
        self.dax = [dspin(x, -1, 1, 3) for x in c["dir_axis"]]
        self.dref = [dspin(x, -1, 1, 3) for x in c["dir_ref"]]
        for lab_, ws_ in (("Axis (0°)", self.dax), ("Towards (90°)", self.dref)):
            for k, w in zip("XYZ", ws_):
                d.addRow(f"{lab_} {k}", w)
        self.span = dspin(float(c["dir_span"]), 1, 360, 1, "°", 15)
        self.step = dspin(float(c["dir_step"]), 1, 90, 1, "°", 5)
        d.addRow("Angles up to", self.span)
        d.addRow("Every", self.step)
        lab = QLabel(HELP)
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def _preset(self):
        k = self.preset.currentData()
        if k:
            _l, c_, r_ = FLUIDS[k]
            self.c.setValue(c_)
            self.rho.setValue(r_)

    def apply(self):
        ws = self.main
        st = ws.study
        if self.f1.value() < self.f0.value():
            raise ValueError("The end frequency must not be below the start frequency.")
        if self.dr.value() > 0 and (np.linalg.norm([w.value() for w in self.dax]) < 1e-9 or
                                    np.linalg.norm(np.cross([w.value() for w in self.dax],
                                                            [w.value() for w in self.dref])) < 1e-9):
            raise ValueError("Directivity: give an axis and a second direction that is not parallel to it.")
        fl = [self.bodies.item(i).data(Qt.UserRole) for i in range(self.bodies.count())
              if self.bodies.item(i).checkState() == Qt.Checked]
        import copy
        before = (copy.deepcopy(ws.geometry), copy.deepcopy(st))
        st.sound_speed, st.fluid_density = self.c.value(), self.rho.value()
        st.n_modes = int(self.n.value())
        st.f_start, st.f_end, st.n_freq = self.f0.value(), self.f1.value(), int(self.nf.value())
        st.harm_zeta = self.zeta.value() / 100.0
        st.probe = [w.value() for w in self.pr]
        st.dyn_probe = None if self.u_auto.isChecked() else [w.value() for w in self.up]
        v = dict(st.vibro or {})
        v.update(modes=self.modes_on.isChecked(), dir_radius=self.dr.value(),
                 dir_axis=[w.value() for w in self.dax], dir_ref=[w.value() for w in self.dref],
                 dir_span=self.span.value(), dir_step=self.step.value())
        names = dict(zip(ws.tess.bodies, ws.tess.body_names)) if ws.tess is not None else {}
        by_name = [b for b, n in names.items() if va.is_fluid_name(n)]
        v["fluid_bodies"] = None if sorted(fl) == sorted(by_name) else [int(b) for b in fl]
        st.vibro = v
        # the sphere around the model: a change renumbers the faces (the geometry is imprinted again)
        enc_new = {"radius": self.enc_r.value()} if self.enclose.isChecked() else None
        enc_old = ws.geometry.get("enclose")
        if (enc_new or None) != (enc_old or None):
            ws._geo_back = (before[0], before[1], ws.tess)     # put back if the sphere cannot be built
            if enc_new:
                ws.geometry["enclose"] = enc_new
            else:
                ws.geometry.pop("enclose", None)
            v["fluid_bodies"] = None
            v["enclose"] = bool(enc_new)
            if st.fixtures or st.loads or v.get("plates"):
                st.fixtures, st.loads, v["plates"] = [], [], []
                ws.statusBar().showMessage("The fluid sphere changed the model's faces: fixtures, loads and plates "
                                           "were cleared - apply them again.", 15000)
            ws.tess = None
            threading.Thread(target=ws._load_geo, daemon=True).start()


class PlatePanel(Panel):
    """A thin plate (Kirchhoff bending plate) on flat outer face(s) of the fluid."""
    wants_faces = True

    def __init__(self, ws, index=None):
        super().__init__("Plate on a fluid face", "material", ws)
        st = ws.study
        plates = va.settings(st)["plates"]
        p = plates[index] if index is not None and index < len(plates) else {"faces": [], "thickness": 1.0,
                                                                              "edge": "simply", "refine": 2}
        self.index = index
        self.add_faces(p.get("faces", []), "Flat face(s) of the fluid the plate lies on")
        g = self.group("Plate")
        self.t = dspin(float(p.get("thickness", 1.0)), 1e-4, 1e4, 4, "mm", 0.1)
        g.addRow("Thickness", self.t)
        self.edge = QComboBox()
        for k, lab in va.EDGES.items():
            self.edge.addItem(lab, k)
        self.edge.setCurrentIndex(max(self.edge.findData(p.get("edge", "simply")), 0))
        g.addRow("Edges", self.edge)
        self.mat = QComboBox()
        self.mat.addItem("(the study's material)", "")
        for name in sorted(materials.LIBRARY):
            self.mat.addItem(name, name)
        if p.get("material"):
            self.mat.setCurrentIndex(max(self.mat.findData(p["material"].get("name", "")), 0))
        g.addRow("Material", self.mat)
        self.refine = dspin(int(p.get("refine", 2)), 0, 4, 0, "", 1)
        g.addRow("Plate refinement (face triangles split 4^n)", self.refine)
        lab = QLabel("<span style='color:#555'>The plate is a thin bending plate on the face (its deflection moves the "
                     "fluid; the fluid's pressure loads it); its other side is unloaded. Each face triangle is split "
                     "into 4^n plate triangles (2 is the default; the bending waves are much shorter than the sound "
                     "waves). Loads on the plate face (Force / Pressure) act on the plate.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def apply(self):
        ws = self.main
        st = ws.study
        if not self.faces.faces:
            raise ValueError("Select the flat face(s) the plate lies on.")
        try:
            va.plate_normal(ws.tess, list(self.faces.faces)) if ws.tess is not None else None
        except ValueError as e:
            raise ValueError(f"Plate: {e}.") from None
        fl, kind = va.classify(st, ws.tess)
        bad = [f for f in self.faces.faces if kind.get(int(f)) != "fluid"]
        if bad:
            raise ValueError(f"Face(s) {bad} are not outer faces of a fluid body: a plate lies on the fluid's "
                             "boundary (tick the fluid bodies in Fluid first).")
        p = {"faces": [int(f) for f in self.faces.faces], "thickness": self.t.value(),
             "edge": self.edge.currentData(), "refine": int(self.refine.value())}
        if self.mat.currentData():
            p["material"] = materials.get(self.mat.currentData()).to_dict()
        v = dict(st.vibro or {})
        plates = list(v.get("plates") or [])
        if self.index is None or self.index >= len(plates):
            plates.append(p)
        else:
            plates[self.index] = p
        v["plates"] = plates
        st.vibro = v


def summary(st) -> str:
    return "Fluid and sound: " + va.summary(st)


def text(ws) -> str:
    """Per solver: coupled modes, the sweep's peak pressure and displacement, the radiated power (results panel)."""
    st = ws.study
    pref = sm.spl_ref(st)
    lines = []
    for r in ws.results:
        v = r.vibro or {}
        bits = []
        if len(v.get("va_mf", [])):
            bits.append("coupled modes " + ", ".join(f"{x:.5g}" for x in v["va_mf"]) + " Hz")
        fs = np.asarray(v.get("va_f", []), float)
        if len(fs):
            pp = np.abs(v["va_pp"])
            i = int(np.argmax(pp))
            bits.append(f"largest |p| at the microphone {pp[i]:.4g} Pa ({float(sm.spl_db([pp[i]], pref)[0]):.1f} dB "
                        f"re {pref * 1e6:g} µPa) at {fs[i]:g} Hz")
            if v.get("probe_kind") and len(v.get("va_up", [])):
                ua = va.u_amp(v["va_up"])
                j = int(np.argmax(ua))
                bits.append(f"largest structure displacement {ua[j] * 1e3:.4g} mm at {fs[j]:g} Hz")
            if v.get("has_power"):
                w = np.asarray(v["va_power"], float)
                j = int(np.argmax(w))
                bits.append(f"largest radiated power {w[j]:.4g} W at {fs[j]:g} Hz")
        lines.append(f"<b>{r.solver.split(' ')[0]}</b>: " + "; ".join(bits))
    return ("<br>".join(lines) + "<br><span style='color:#555'>Monolithic u-p (structure displacement + fluid pressure "
            f"solved together), structural damping ratio {st.harm_zeta * 100:g} %. Radiated power = the sound power "
            "leaving through the anechoic / open-space faces of the model as drawn (a symmetric quarter / eighth model "
            "gives that share).</span>")


def curves(ws):
    """[(title, unit, [(solver, x, y)], logy, xlabel)] graphs of the sweep and the directivity."""
    out = []
    rs = [r for r in ws.results if r.vibro and len(r.vibro.get("va_f", []))]
    if not rs:
        return out
    nm = lambda r: r.solver.split(" ")[0]           # noqa: E731
    out.append(("Sound pressure amplitude at the microphone", "Pa",
                [(nm(r), r.vibro["va_f"], np.abs(r.vibro["va_pp"])) for r in rs], True, "Hz"))
    pref = sm.spl_ref(ws.study)
    out.append((f"Sound pressure level at the microphone (dB re {pref * 1e6:g} µPa)", "dB",
                [(nm(r), r.vibro["va_f"], sm.spl_db(np.abs(r.vibro["va_pp"]), pref)) for r in rs], False, "Hz"))
    if rs[0].vibro.get("probe_kind"):
        out.append(("Structure displacement amplitude at the response point", "mm",
                    [(nm(r), r.vibro["va_f"], va.u_amp(r.vibro["va_up"]) * 1e3) for r in rs], True, "Hz"))
    if rs[0].vibro.get("has_power"):
        out.append(("Radiated sound power", "W", [(nm(r), r.vibro["va_f"], r.vibro["va_power"]) for r in rs], True,
                    "Hz"))
    if np.size(rs[0].vibro.get("va_ring", [])):
        out.append((f"Directivity at {float(rs[0].vibro['va_f'][-1]):g} Hz: |p| on the ring", "Pa",
                    [(nm(r), r.vibro["va_ring_ang"], np.abs(r.vibro["va_ring"][-1])) for r in rs], False, "°"))
    return out
