"""Flutter study (close-out B14) in the parametric study window: a 2-D channel with a fixed cylinder and an elastic flap
behind it; the flow makes the flap vibrate (transient fluid-structure interaction). Every dimension and material value
is editable; File > Examples loads the Turek-Hron benchmark cases (FSI1 steady, FSI2 / FSI3 flutter). Solved by
FEniCSx (monolithic ALE) and Elmer (partitioned FlowSolve + ElasticSolve + MeshSolve) - modules/structural/flutter.py;
results: the verdict banner, the value table per solver (mean, amplitude and frequency of point A's displacement, drag
and lift, against the published values for a benchmark case), the histories as graphs and the flap and flow animated."""
from __future__ import annotations

import os

import numpy as np
import pyvista as pv
from PySide6.QtGui import QAction

from ..modules.structural import flutter as FL
from .param_domains import Meta, Group, View, Graph, Spec, solid, field, box, cylinder, ok_results, STEEL, WALL, \
    WATER, RED, DARK
from .param_ws import ParamWorkspace

HERE = os.path.dirname(os.path.abspath(__file__))
REF_DATA = os.path.join(os.path.dirname(os.path.dirname(HERE)), "tests", "data")
COLOURS = {"FEniCSx": "#1f6fd1", "Elmer": "#e07b16"}
KIND_LABELS = {"transient": "Over time (flutter: the flap may vibrate)", "steady": "Steady (the flap's rest position)"}


def to_params(p):
    """GUI values -> the solver's parameter set (SI): Young's modulus -> shear modulus."""
    q = {k: v for k, v in p.items()}
    E, nu = float(p["E_s"]), float(p["nu_s"])
    q["mu_s"] = E / (2.0 * (1.0 + nu))
    q.pop("E_s", None)
    q["rigid"] = False
    q["structure_only"] = False
    q["g"] = 0.0
    return q


def from_preset(name):
    """A published case as GUI values."""
    q = FL.preset(name)
    out = {k: q[k] for k in ("L", "H", "cx", "cy", "r", "flap_l", "flap_h", "rho_f", "nu_f", "U", "ramp", "rho_s",
                             "nu_s", "kind")}
    out["E_s"] = 2.0 * float(q["mu_s"]) * (1.0 + float(q["nu_s"]))
    out["t_end"] = float(q["t_end"]) if q["kind"] == "transient" else 15.0
    out["dt"] = float(q["dt"]) if q["kind"] == "transient" else 0.01
    # coarse mesh over time (FSI2 on it: FEniCSx ~35 min on this PC, every scored output within its tolerance),
    # normal for the steady case (seconds)
    out["level"] = 1 if q["kind"] == "transient" else 2
    return out


class FlutterSpec(Spec):
    reference = "the values published for this case by S. Turek and J. Hron, TU Dortmund"
    fineness = ("To see whether the mesh and the time step are fine enough, run again with a finer Mesh, then with "
                "half the Time step: the answer should hardly change.")
    key, short, icon, study_name = "flutter", "Flutter (FSI)", "velocity", "Flutter 1"
    title = "Flutter: an elastic flap behind a cylinder, vibrating in the flow (2-D transient fluid-structure interaction)"

    def __init__(self):
        d = from_preset("FSI2")
        m = lambda lab, k, lo, hi, dec, step, unit="m", tip="": Meta(lab, d[k], unit, lo, hi, dec, step, tip=tip)  # noqa: E731
        self.meta = {
            "L": m("Channel length", "L", 0.05, 100.0, 4, 0.1),
            "H": m("Channel height", "H", 0.01, 50.0, 4, 0.01),
            "cx": m("Cylinder centre x (from the inflow)", "cx", 0.001, 100.0, 4, 0.01),
            "cy": m("Cylinder centre y (from the bottom wall)", "cy", 0.001, 50.0, 4, 0.01,
                    tip="0.2 in the benchmark: slightly below the middle (0.205) on purpose - the flow is not symmetric"),
            "r": m("Cylinder radius", "r", 0.0005, 10.0, 4, 0.005),
            "flap_l": m("Flap length (behind the cylinder)", "flap_l", 0.001, 50.0, 4, 0.01),
            "flap_h": m("Flap thickness", "flap_h", 0.0002, 5.0, 4, 0.002),
            "rho_f": m("Fluid density", "rho_f", 0.01, 30000.0, 2, 10.0, "kg/m³"),
            "nu_f": m("Kinematic viscosity", "nu_f", 1e-7, 10.0, 7, 1e-4, "m²/s"),
            "U": m("Mean inflow velocity", "U", 0.0, 1000.0, 4, 0.1, "m/s",
                   tip="Parabolic profile, maximum 1.5 x the mean"),
            "ramp": m("Smooth start (inflow raised over)", "ramp", 0.0, 1000.0, 3, 0.5, "s",
                      tip="(1 - cos(pi t / T)) / 2 - the benchmark uses 2 s; 0 = full inflow at once"),
            "rho_s": m("Flap density", "rho_s", 0.1, 30000.0, 2, 100.0, "kg/m³"),
            "E_s": m("Flap Young's modulus", "E_s", 1.0, 1e12, 1, 1e5, "Pa",
                     tip="St. Venant-Kirchhoff material (large deflection), plane strain"),
            "nu_s": m("Flap Poisson's ratio", "nu_s", 0.0, 0.49, 3, 0.05, ""),
            "kind": Meta("Analysis", d["kind"], choices=["transient", "steady"], labels=KIND_LABELS),
            "t_end": m("End time", "t_end", 0.001, 1000.0, 4, 1.0, "s",
                       tip="Long enough for the smooth start, for the swing to grow and for five equal swings after "
                           "that"),
            "dt": m("Time step", "dt", 1e-5, 1.0, 5, 0.001, "s",
                    tip=f"At least {FL.STEPS_PER_SWING} steps in one swing of the flap; the results say how many it "
                        "had. Published cases: 0.01 s (FSI2), 0.002 s (FSI3)"),
            "level": Meta("Mesh", d["level"], choices=[1, 2, 3, 4],
                          labels={1: "Coarse (fast)", 2: "Normal", 3: "Fine", 4: "Very fine (slow)"}),
        }
        self.groups = [
            Group("channel", "Channel", "body", ["L", "H"], lambda p: f"{p['L']:g} x {p['H']:g} m (2-D)",
                  note="A flat (2-D) channel: the flow enters on the left, faster in the middle than at the walls, and "
                       "leaves freely on the right. This study has its own shape, a flap behind a cylinder; your own "
                       "CAD part cannot be used here."),
            Group("cylinder", "Cylinder", "body", ["cx", "cy", "r"],
                  lambda p: f"r {p['r']:g} m at ({p['cx']:g}, {p['cy']:g}) m, fixed"),
            Group("flap", "Flap", "body", ["flap_l", "flap_h"],
                  lambda p: f"{p['flap_l']:g} x {p['flap_h']:g} m, attached to the cylinder",
                  note="The elastic flap is attached to the back of the cylinder along its whole thickness. Point A "
                       "(the middle of its free end) is where the displacement is reported."),
            Group("fluid", "Fluid", "velocity", ["rho_f", "nu_f", "U", "ramp"], self._fluid_text,
                  note=lambda p: "Reynolds number (mean velocity x cylinder diameter / viscosity): "
                                 f"{self._re(p):.4g}. This study computes smooth flow only, up to {FL.RE_MAX:g}."),
            Group("material", "Flap material", "material", ["rho_s", "E_s", "nu_s"],
                  lambda p: f"{p['rho_s']:g} kg/m³, E {p['E_s']:.4g} Pa, nu {p['nu_s']:g}"),
            Group("analysis", "Analysis", "graph", ["kind", "t_end", "dt"], self._analysis_text,
                  visible=lambda p, k: k == "kind" or p["kind"] == "transient", note=self._analysis_note),
            Group("mesh", "Mesh", "mesh", ["level"], lambda p: self.meta["level"].choice_label(p["level"]).lower(),
                  note="Second-order triangles, fine on the flap and the cylinder. Both solvers use the same mesh."),
        ]

    # ---------------------------------------------------------------- text
    @staticmethod
    def _re(p):
        return float(p["U"]) * 2 * float(p["r"]) / max(float(p["nu_f"]), 1e-30)

    def _fluid_text(self, p):
        return f"{p['rho_f']:g} kg/m³, nu {p['nu_f']:g} m²/s, inflow {p['U']:g} m/s (Re {self._re(p):.3g})"

    @staticmethod
    def _analysis_note(p):
        if p["kind"] == "steady":
            return "Steady: the rest position of the flap in the flow. A flap that flutters has none: choose Over time."
        t = ""
        if float(p["U"]) > 0:
            T = FL.shedding_time(p)
            t = (f" At this speed vortices leave the cylinder about every {T:.3g} s, and a flap that flutters swings "
                 f"about as fast: use a Time step of {T / FL.STEPS_PER_SWING:.2g} s or less.")
        return ("The flap starts from rest and the inflow is raised smoothly. Results come from the last full swing, "
                "once five swings are equal; the published case FSI2 needs 15 s." + t +
                " To find the speed at which flutter starts, run several inflow velocities: below it the flap comes to "
                "rest, above it the swing stays.")

    def _analysis_text(self, p):
        if p["kind"] == "steady":
            return "steady"
        return f"over time to {p['t_end']:g} s, step {p['dt']:g} s ({int(round(p['t_end'] / p['dt'])):,} steps)"

    def ready_text(self):
        return ("File > Examples has the Turek-Hron benchmark cases. Double-click an item of the tree to change the "
                "model, then Run.")

    # ---------------------------------------------------------------- checks and solvers
    def check(self, p):
        return FL.check(to_params(p))

    def solver_list(self):
        return [(FL.SOLVERS[k][0], FL.SOLVERS[k][1]) for k in ("fenicsx", "elmer")]

    def missing(self, disabled):
        out = []
        if "FEniCSx" not in disabled and not FL.fenicsx_available():
            out.append("FEniCSx is not installed (Help > Install the Windows solver pack) - switch it off under "
                       "Solvers to run Elmer alone")
        if "Elmer" not in disabled:
            from ..modules.structural.run_elmer import find_elmer
            if not find_elmer():
                out.append("Elmer was not found (%USERPROFILE%\\ElmerFEM) - switch it off under Solvers to run FEniCSx "
                           "alone")
        return out

    def solve(self, p, workdir, disabled, progress):
        keys = [k for k in ("fenicsx", "elmer") if FL.SOLVERS[k][0] not in disabled]
        q = to_params(p)
        res = FL.solve(q, workdir, solvers=keys, level=int(p["level"]), log=progress)
        # the columns are the solvers that gave a result: FL.compare builds every row from those alone (review
        # 2026-12-24: a failed solver kept its column, so the values stood under the wrong solver); the failures
        # stay in "res" for the banner
        names = [r["name"] for r in res["results"] if "error" not in r]
        out = {"status": res["status"], "rows": res["rows"], "names": names, "short": names,
               "res": [{k: v for k, v in r.items() if k in ("name", "error")} for r in res["results"]],
               "notes": list(res["notes"]), "headline": res.get("headline"), "case": res.get("case"),
               "mesh": res["mesh"], "params": q,
               "runs": [{k: r[k] for k in ("name", "key", "out", "raw", "info") if k in r}
                        for r in res["results"] if "error" not in r]}
        worst = [sp / tol for _l, _v, sp, tol, _e in res["rows"] if sp is not None and tol]
        out["detail"] = ", ".join(names) + (f"; largest difference / tolerance {max(worst):.2g}" if worst else "")
        if res.get("case") and p["kind"] == "transient":
            out["notes"].append(f"Published values: Turek & Hron {res['case']} (FeatFlow, TU Dortmund).")
        return out

    # ---------------------------------------------------------------- drawing (millimetres, the 2-D plane is x-z)
    def camera(self):
        return (0.0, -1.0, 0.0), (0.0, 0.0, 1.0)

    def geometry(self, p):
        L, H = float(p["L"]) * 1e3, float(p["H"]) * 1e3
        cx, cy, r = float(p["cx"]) * 1e3, float(p["cy"]) * 1e3, float(p["r"]) * 1e3
        fl, fh = float(p["flap_l"]) * 1e3, float(p["flap_h"]) * 1e3
        t = 0.02 * H
        dep = 0.12 * H
        sh = [solid("bottom wall", box(0, L, -dep / 2, dep / 2, -t, 0), WALL, opacity=0.7),
              solid("top wall", box(0, L, -dep / 2, dep / 2, H, H + t), WALL, opacity=0.7),
              solid("cylinder", cylinder((cx, 0, cy), (0, 1, 0), r, dep), DARK),
              solid("flap", box(cx, cx + r + fl, -dep / 2 * 0.9, dep / 2 * 0.9, cy - fh / 2, cy + fh / 2), STEEL),
              solid("fluid", box(0, L, -dep / 2 * 0.5, dep / 2 * 0.5, 0, H), WATER, opacity=0.12, cap=None)]
        # inflow profile arrows
        for yy in np.linspace(0.15, 0.85, 5) * H:
            prof = 4 * yy * (H - yy) / (H * H)
            a = pv.Arrow(start=(-0.12 * H * prof - 0.02 * H, 0, yy), direction=(1, 0, 0), scale=0.12 * H * prof + 1e-9,
                         tip_length=0.3, tip_radius=0.1, shaft_radius=0.04)
            sh.append(solid(f"inflow{yy:.0f}", a, RED, cap=None, in_bounds=False))
        xa, ya = (cx + r + fl), cy
        sh.append(solid("point A", pv.Sphere(radius=0.25 * fh + 0.002 * H, center=(xa, -dep / 2, ya)), RED, cap=None,
                        in_bounds=False))
        return sh

    # ---------------------------------------------------------------- results
    @staticmethod
    def _tris(m):
        """6-node triangles -> 4 linear sub-triangles each, per part."""
        tri, tt = np.asarray(m["tri"]), np.asarray(m["tri_tag"])
        sub = np.concatenate([tri[:, [0, 3, 5]], tri[:, [3, 1, 4]], tri[:, [5, 4, 2]], tri[:, [3, 4, 5]]])
        tag = np.tile(tt, 4)
        return sub, tag

    def _frames(self, run):
        path = (run.get("raw") or {}).get("frames")
        if not path or not os.path.isfile(path):
            return None
        z = np.load(path)
        if not len(z["t"]):
            return None
        return {k: z[k] for k in ("t", "u", "vmag")}

    def views(self, p, out):
        vs = []
        try:
            m = dict(np.load(out["mesh"]))
        except (OSError, KeyError, ValueError):
            return [View("Model", lambda _k: self.geometry(p))]
        sub, tag = self._tris(m)
        X = np.asarray(m["X"], float)
        fluid_f = np.c_[np.full((tag == 1).sum(), 3), sub[tag == 1]].ravel()
        solid_f = np.c_[np.full((tag == 2).sum(), 3), sub[tag == 2]].ravel()
        vmax = max([float(np.max(fr["vmag"])) for fr in (self._frames(r) for r in out.get("runs", [])) if fr is not None]
                   or [1.0])
        for run in out.get("runs", []):
            fr = self._frames(run)
            if fr is None:
                continue
            n = len(fr["t"])

            def shapes(k, fr=fr):
                k = min(max(int(k), 0), len(fr["t"]) - 1)
                P = np.c_[(X[:, 0] + fr["u"][k][:, 0]) * 1e3, np.zeros(len(X)), (X[:, 1] + fr["u"][k][:, 1]) * 1e3]
                fl = pv.PolyData(P, fluid_f)
                fl.point_data["|v| [m/s]"] = np.asarray(fr["vmag"][k], float)
                so = pv.PolyData(P + np.array([0.0, -0.5, 0.0]), solid_f)
                return [field("flow", fl, "|v| [m/s]", (0.0, vmax), "|v| [m/s]", cmap="turbo", cap=None),
                        solid("flap", so, STEEL, cap=None, smooth=False, show_edges=False)]
            cap = (f"Computed by {run['name']}: the flow speed on the moving mesh and the flap (grey) at the time "
                   f"shown - displacements true to scale. "
                   + ((("The last part of the run (its periodic state), " if any(
                       (run.get("out") or {}).get(k) is not None for k in ("uy_amp", "lift_amp"))
                       else "The last part of the run, ") + f"{n} frames.") if n > 1 else "Rest position."))
            vs.append(View(f"Flap and flow ({run['name']})", shapes, frames=n, start=n - 1 if n > 1 else 0,
                           frame_text=lambda k, fr=fr: f"t = {float(fr['t'][min(int(k), len(fr['t']) - 1)]):.4f} s",
                           caption=cap))
        return vs or [View("Model", lambda _k: self.geometry(p))]

    def _ref_history(self, out):
        case = out.get("case")
        if case not in ("FSI2", "FSI3"):
            return None
        f = os.path.join(REF_DATA, f"turek_hron_{case.lower()}_ref.csv")
        if not os.path.isfile(f):
            return None
        z = np.loadtxt(f, delimiter=",", comments="#", skiprows=3)
        return dict(t=z[:, 0], ux=z[:, 1], uy=z[:, 2], drag=z[:, 3], lift=z[:, 4])

    def graphs(self, p, out):
        runs = out.get("runs", [])
        ref = self._ref_history(out)
        # the published history (FSI2: t = 10 - 14.6 s, FSI3: 5 - 6.4 s) only when the run reaches it - on a short run
        # it would squeeze the run's own curves into the left edge
        t_run = max([max((r.get("raw") or {}).get("t", [0.0]) or [0.0]) for r in runs] or [0.0])
        if ref is not None and t_run < float(ref["t"][0]):
            ref = None
        gs = []
        steady = p["kind"] == "steady" or all(len((r.get("raw") or {}).get("t", [])) <= 1 for r in runs)
        labels = {"uy": ("y-displacement of A", "m"), "ux": ("x-displacement of A", "m"), "drag": ("Drag", "N/m"),
                  "lift": ("Lift", "N/m")}
        if steady:
            for key, (lab, unit) in labels.items():
                def plot(ax, _k, key=key, lab=lab, unit=unit):
                    vals = [(r["name"], (r.get("out") or {}).get(key)) for r in runs]
                    vals = [(n, v) for n, v in vals if v is not None]
                    ax.bar(range(len(vals)), [v for _n, v in vals], color=[COLOURS.get(n, "#555") for n, _v in vals])
                    ax.set_xticks(range(len(vals)))
                    ax.set_xticklabels([n for n, _v in vals])
                    # the published value of this output, its row found by the output's key (review 2026-12-24: "Drag"
                    # never matched the row "drag (cylinder + flap) [N/m]" - no published line on drag and lift)
                    want = {f"{l_} [{u_}]" for k_, l_, u_, _r, _t in FL.scored(out.get("params") or to_params(p))[0]
                            if k_ == key}
                    refv = next((row[4] for row in out.get("rows", []) if row[0] in want and row[4] is not None), None)
                    if refv is not None:
                        ax.axhline(refv, color="black", ls="--", lw=1, label=f"published {refv:.5g}")
                    ax.set_ylabel(f"{lab} [{unit}]")

                def series(key=key, lab=lab, unit=unit):
                    return [(r["name"], ([0], [(r.get("out") or {}).get(key)]), ("-", f"{lab} [{unit}]")) for r in runs]
                gs.append(Graph(f"{lab} by solver", plot, series))
            return gs
        for key, (lab, unit) in labels.items():
            def plot(ax, _k, key=key, lab=lab, unit=unit):
                for r in runs:
                    raw = r.get("raw") or {}
                    ax.plot(raw.get("t", []), raw.get(key, []), color=COLOURS.get(r["name"]), lw=1.0, label=r["name"])
                    win = (r.get("out") or {}).get(key + "_window")
                    if win:
                        ax.axvspan(win[0], win[1], color=COLOURS.get(r["name"], "#888"), alpha=0.08)
                if ref is not None:
                    ax.plot(ref["t"], ref[key], color="black", lw=0.8, ls="--",
                            label=f"published {out.get('case')} (Turek & Hron, its own time span)")
                ax.set_xlabel("time [s]")
                ax.set_ylabel(f"{lab} [{unit}]")

            def series(key=key, lab=lab, unit=unit):
                s = [(r["name"], ((r.get("raw") or {}).get("t", []), (r.get("raw") or {}).get(key, [])),
                      ("t [s]", f"{lab} [{unit}]")) for r in runs]
                if ref is not None:
                    s.append((f"published {out.get('case')}", (ref["t"], ref[key]), ("t [s]", f"{lab} [{unit}]")))
                return s
            gs.append(Graph(f"{lab} over time", plot, series))
        return gs


class FlutterWorkspace(ParamWorkspace):
    """The parametric window with a File menu: File > Examples loads the Turek-Hron cases."""

    def __init__(self, workdir=None, name=None):
        super().__init__(FlutterSpec(), workdir=workdir, name=name)
        self.key = "flutter"
        mb = self.menuBar()
        fm = mb.addMenu("&File")
        ex = fm.addMenu("Examples")
        self.example_actions = {}
        for case, text in (("FSI1", "Turek-Hron FSI1: steady flap (Re 20) - seconds"),
                           ("FSI2", "Turek-Hron FSI2: flutter, heavy flap (Re 100) - long run"),
                           ("FSI3", "Turek-Hron FSI3: flutter, light stiff flap (Re 200) - long run")):
            a = QAction(text, self)
            a.triggered.connect(lambda _=False, c=case: self.load_example(c))
            ex.addAction(a)
            self.example_actions[case] = a

    def load_example(self, case):
        """Every value of a published case (the dimensions stay editable afterwards)."""
        if self._job is not None:
            self.statusBar().showMessage("The study is running - stop the run before loading an example.", 15000)
            return False
        self.close_panel()                        # (an open panel's old values would be applied over the example)
        self.close_results()
        self.p = from_preset(case)
        self._changed()
        self.statusBar().showMessage(f"Turek-Hron {case} loaded - every value can be changed; Run to solve.")
        return True
