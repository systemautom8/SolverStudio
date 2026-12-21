"""Composite damage in the structural workspace (close-out item C6): the Damage panel, the results text and the
load-displacement graph. The study itself: modules/structural/composite_damage.py; the laminate and its strengths
are set in the Composite panel."""
from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import QComboBox, QLabel, QCheckBox

from impactstudio.gui.panels import Panel, dspin
from ..modules.structural import composite_damage as cd, clt

# fracture energies (N/mm = kJ/m^2) with their sources (docs/research_composite_damage.md section 7)
ENERGY_PRESETS = {
    "IM7-8552 (Camanho et al. 2007; Gmc = G6)": dict(Gft=81.5, Gfc=106.3, Gmt=0.2774, Gmc=0.7879),
    "T300 family (Maimi et al., NASA TM-2006-214282)": dict(Gft=89.83, Gfc=78.27, Gmt=0.23, Gmc=0.76),
}
# residual thermal stress (curing): ply expansion along / across the fibre (1e-6 / degC) and the temperature change
# from the stress-free temperature (degC), with sources (docs/research_composite_damage.md sections 6, 6b)
THERMAL_PRESETS = {
    "IM7-8552 (Camanho et al. 2007)": dict(cte1=-5.5, cte2=25.8, dT=-155.0),
}
HELP = ("<span style='color:#555'>The laminate, its plies and the strengths Xt, Xc, Yt, Yc, S12 are set in "
        "Composite. Initiation: Hashin's four modes (fibre / matrix, tension / compression) or Puck's action-plane "
        "criterion (fibre fracture, inter-fibre modes A, B, C). Ply discount: a failed mode loses its stiffness at "
        "once (fibre: E1; matrix: E2; both take G12 and nu12). Continuum damage: each mode softens after initiation, "
        "linearly (Abaqus) or exponentially (Maimí et al.: the same fracture energy, twice the initial slope); its "
        "fracture energy is spread over the element (characteristic length: the cube root of the element volume, "
        "or the length given). An element too large for its energy (Lc > 2 E G / X²) either starts at the lowered "
        "strength √(2 E G / Lc) or keeps its strength and fails at once (use that for coarse elements away from the "
        "damage). The crack band needs the damage to localise into one element row: in a multidirectional "
        "laminate much finer elements spread the fibre damage and overestimate the strength (carbon / epoxy "
        "quasi-isotropic: about 1 mm). Viscous regularisation (Abaqus): damage follows its rate-independent value "
        "with a delay η (a fraction of the load ramp) - a small η lets the steps converge where a matrix crack "
        "pops in; η → 0 is rate-independent. Residual thermal stress: the temperature change from curing is "
        "applied first with no load. First-"
        "ply failure = the first mode that fails; ultimate = the largest load reached (converged). Two independent "
        "solvers (scikit-fem, FEniCSx). No delamination; plane-stress ply criteria.</span>")


class DamagePanel(Panel):
    """Damage model, criterion, loading and fracture energies of a composite damage study."""

    def __init__(self, ws):
        super().__init__("Composite damage (progressive ply failure)", "graph", ws)
        c = cd.settings(ws.study)
        f = self.group("Damage model")
        self.method = QComboBox()
        for k, v in cd.METHODS.items():
            self.method.addItem(v, k)
        self.method.setCurrentIndex(max(self.method.findData(c["method"]), 0))
        f.addRow("Model", self.method)
        self.crit = QComboBox()
        for k, v in cd.CRITERIA.items():
            self.crit.addItem(v, k)
        self.crit.setCurrentIndex(max(self.crit.findData(c["criterion"]), 0))
        f.addRow("Initiation", self.crit)
        self.alpha = dspin(float(c["alpha"]), 0, 1, 2, "", 1)
        f.addRow("Hashin shear coefficient α (fibre tension)", self.alpha)
        self.st_ = dspin(float(c["ST"] or 0), 0, 1e5, 2, "MPa", 5)
        f.addRow("Transverse shear strength S_T (0 = Yc / 2)", self.st_)
        self.ppt = dspin(float(c["p_pl_t"] or clt.PUCK_CFRP["p_pl_t"]), 0.01, 1, 3, "", 0.05)
        self.ppc = dspin(float(c["p_pl_c"] or clt.PUCK_CFRP["p_pl_c"]), 0.01, 1, 3, "", 0.05)
        f.addRow("Puck p⊥∥(+) (CFRP 0.35, GFRP 0.30)", self.ppt)
        f.addRow("Puck p⊥∥(−) (CFRP 0.30, GFRP 0.25)", self.ppc)
        e = self.group("Fracture energies (continuum damage)")
        self.epre = QComboBox()
        self.epre.addItem("(values below)", "")
        for k in ENERGY_PRESETS:
            self.epre.addItem(k, k)
        self.epre.currentIndexChanged.connect(self._energy_preset)
        e.addRow("Preset", self.epre)
        self.G = {}
        for k, lab in (("Gft", "Fibre tension G_ft"), ("Gfc", "Fibre compression G_fc"),
                       ("Gmt", "Matrix tension G_mt"), ("Gmc", "Matrix compression G_mc")):
            self.G[k] = dspin(float(c[k] or 0), 0, 1e4, 4, "N/mm", 0.1)
            e.addRow(lab, self.G[k])
        self.lc = dspin(float(c["lc"] or 0), 0, 1e4, 4, "mm", 0.1)
        e.addRow("Characteristic length (0 = from each element)", self.lc)
        self.soft = QComboBox()
        for k, v in cd.SOFTENING.items():
            self.soft.addItem(v, k)
        self.soft.setCurrentIndex(max(self.soft.findData(c["softening"]), 0))
        e.addRow("Softening after initiation", self.soft)
        self.cband = QComboBox()
        for k, v in cd.CRACK_BAND.items():
            self.cband.addItem(v, k)
        self.cband.setCurrentIndex(max(self.cband.findData(c["crack_band"]), 0))
        e.addRow("Element larger than 2EG/X²", self.cband)
        self.visc = dspin(float(c["visc"] or 0), 0, 1, 5, "", 1e-4)
        e.addRow("Viscous regularisation η (0 = none)", self.visc)
        t = self.group("Residual thermal stress (curing)")
        self.tpre = QComboBox()
        self.tpre.addItem("(values below)", "")
        for k in THERMAL_PRESETS:
            self.tpre.addItem(k, k)
        self.tpre.currentIndexChanged.connect(self._thermal_preset)
        t.addRow("Preset", self.tpre)
        self.dT = dspin(float(c["dT"] or 0), -1000, 1000, 1, "°C", 5)
        t.addRow("Temperature change (0 = none)", self.dT)
        self.cte = {k: dspin(float(c[k] or 0), -1000, 1000, 3, "×10⁻⁶/°C", 0.5) for k in ("cte1", "cte2")}
        t.addRow("Thermal expansion along the fibre α1", self.cte["cte1"])
        t.addRow("Thermal expansion across the fibre α2", self.cte["cte2"])
        g = self.group("Loading")
        self.ctl = QComboBox()
        for k, v in cd.CONTROLS.items():
            self.ctl.addItem(v, k)
        self.ctl.setCurrentIndex(max(self.ctl.findData(c["control"]), 0))
        g.addRow("Control", self.ctl)
        self.xmax = dspin(float(c["x_max"] or 0), -1e6, 1e6, 5, "", 0.1)
        g.addRow("End of the load (factor / mm / strain; 0 = until failure)", self.xmax)
        self.steps = dspin(int(c["steps"]), 1, 10000, 0, "", 10)
        g.addRow("Increments (continuum damage)", self.steps)
        self.N = [dspin(float(x), -1e7, 1e7, 3, "N/mm", 10) for x in c["N"]]
        for lab, w in zip(("Nx (along direction 1)", "Ny (along direction 2)", "Nxy"), self.N):
            g.addRow(lab, w)
        self.strain_ctl = QCheckBox("Coupon: drive the strain of the non-zero resultant (goes past the peak)")
        self.strain_ctl.setChecked(c["coupon_ctrl"] is not None)
        g.addRow(self.strain_ctl)
        lab = QLabel(HELP)
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        self.method.currentIndexChanged.connect(self._enable)
        self.ctl.currentIndexChanged.connect(self._enable)
        self._enable()

    def _energy_preset(self, *_):
        k = self.epre.currentData()
        for kk, v in ENERGY_PRESETS.get(k, {}).items():
            self.G[kk].setValue(v)

    def _thermal_preset(self, *_):
        k = self.tpre.currentData()
        for kk, v in THERMAL_PRESETS.get(k, {}).items():
            (self.dT if kk == "dT" else self.cte[kk]).setValue(v)

    def _enable(self, *_):
        cdm = self.method.currentData() == "cdm"
        for w in list(self.G.values()) + [self.lc, self.steps, self.epre, self.soft, self.cband, self.visc]:
            w.setEnabled(cdm)
        if cdm:
            self.crit.setCurrentIndex(max(self.crit.findData("hashin"), 0))
        self.crit.setEnabled(not cdm)
        coup = self.ctl.currentData() == "coupon"
        for w in self.N + [self.strain_ctl]:
            w.setEnabled(coup)

    def apply(self):
        st = self.main.study
        N = [w.value() for w in self.N]
        ctrl = None
        if self.ctl.currentData() == "coupon" and self.strain_ctl.isChecked():
            nz = [i for i, x in enumerate(N) if x != 0]
            if len(nz) != 1:
                raise ValueError("Strain control of a coupon: give one non-zero resultant.")
            ctrl = nz[0]
        if self.dT.value() != 0 and not any(w.value() for w in self.cte.values()):
            raise ValueError("Residual thermal stress: give the thermal expansion along and across the fibre "
                             "(×10⁻⁶/°C), or set the temperature change to 0.")
        st.damage = {"method": self.method.currentData(), "criterion": self.crit.currentData(),
                     "control": self.ctl.currentData(), "x_max": self.xmax.value(), "steps": int(self.steps.value()),
                     "lc": self.lc.value(), "alpha": self.alpha.value(), "ST": self.st_.value(),
                     "p_pl_t": self.ppt.value(), "p_pl_c": self.ppc.value(), "N": N, "coupon_ctrl": ctrl,
                     "softening": self.soft.currentData(), "crack_band": self.cband.currentData(),
                     "visc": self.visc.value(),
                     "dT": self.dT.value(), **{k: w.value() for k, w in self.cte.items()},
                     **{k: w.value() for k, w in self.G.items()}}


def summary(st) -> str:
    return cd.summary(st)


def _units(st):
    c = cd.settings(st)
    if c["control"] == "coupon":
        return "N/mm", "strain"
    if c["control"] == "disp":
        return "N", "mm"
    return "load factor", "mm"


def text(ws) -> str:
    """Per solver: first-ply failure (ply, mode), ultimate load, the plies' damage at the ultimate (results panel)."""
    st = ws.study
    pu, du = _units(st)
    from ..modules.structural import laminate
    plies = laminate.plies(st.ortho)
    lines = []
    for r in ws.results:
        c = r.cdamage or {}
        if not c:
            continue
        v = cd.numbers(r)
        k = int(c.get("fpf_ply", 0))
        m_ = clt.MODES[int(c.get("fpf_mode", 0))]
        crit = cd.settings(st)["criterion"] if c.get("method") == "discount" else "hashin"
        where = (f"ply {k + 1} ({plies[k][1]:g}°), {clt.MODE_TEXT[m_]}" if 0 <= k < len(plies) else clt.MODE_TEXT[m_])
        dmg = c.get("plies_peak") or []
        dtxt = ", ".join(f"{i + 1}: fibre {max(d[0], d[1]):.2f} / matrix {max(d[2], d[3]):.2f}"
                         for i, d in enumerate(dmg))
        lines.append(f"<b>{r.solver.split(' ')[0]}</b>: first-ply failure {v['P_fpf']:.5g} {pu} ({where}, "
                     f"{'Hashin' if crit == 'hashin' else 'Puck'}"
                     + ("" if v["fpf_reached"] else "; predicted - beyond the end of the load") + "); "
                     + (f"ultimate {v['P_ult']:.5g} {pu} at {v['U_ult']:.5g} {du}" if v["reached"] else
                        f"<b>ultimate load not reached</b>: still carrying {v['P_ult']:.5g} {pu} at the end of the "
                        "load - raise 'End of the load' to find it") + (f"; largest damage per ply at the ultimate - {dtxt}" if dtxt else ""))
    c = cd.settings(st)
    meth = cd.METHODS.get(c["method"], "")
    if c["method"] == "cdm":
        meth += f", {c['softening']} softening"
    if float(c["dT"] or 0):
        meth += (f"; residual thermal stress of ΔT {float(c['dT']):g} °C (α1 {float(c['cte1'] or 0):g}, "
                 f"α2 {float(c['cte2'] or 0):g} ×10⁻⁶/°C) before the load")
    return "<br>".join(lines) + f"<br><span style='color:#555'>{meth}. Damage 0 = intact, 1 = fully failed.</span>"


def curves(ws):
    """[(title, yunit, [(solver, x, y)], xlabel)] the load-displacement curve of every solver."""
    pu, du = _units(ws.study)
    rs = [r for r in ws.results if r.cdamage]
    if not rs:
        return []
    out = [(f"Load against displacement ({pu} vs {du})", pu,
            [(r.solver.split(" ")[0], np.asarray(r.cdamage["curve"])[:, 2], np.asarray(r.cdamage["curve"])[:, 1])
             for r in rs], du)]
    return out


FIELDS = [("cd_fp", "Fibre damage at the ultimate load (largest of the plies at a node)", "fibre_peak"),
          ("cd_mp", "Matrix damage at the ultimate load (largest of the plies at a node)", "matrix_peak"),
          ("cd_fe", "Fibre damage at the end of the run", "fibre_end"),
          ("cd_me", "Matrix damage at the end of the run", "matrix_end")]
