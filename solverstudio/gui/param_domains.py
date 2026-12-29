"""What each parametric study is: its values (grouped as feature-tree items), its 3-D model built from them, its
solvers, and its results as 3-D plots and graphs. The window around them is param_ws.ParamWorkspace.

Every model is drawn in millimetres. A 3-D result that does not come from the solvers (an analytic illustration)
says so in its name."""
from __future__ import annotations

import math

import numpy as np
import pyvista as pv

from ..modules.systems import domains as D

# colours of the drawn materials
STEEL = "#b9c3cd"
IRON = "#7f8994"
COPPER = "#c8773a"
GLASS = "#8fd0e8"
WATER = "#3d8fd6"
WALL = "#9aa5b1"
DARK = "#4a525c"
RED = "#d23a3a"
GREEN = "#2e9d48"


# ======================================================================= description classes
class Meta:
    """One value of a study: label, default, unit and the range a user may enter."""

    def __init__(self, label, default, unit="", lo=0.0, hi=1e9, dec=3, step=1.0, integer=False, choices=None,
                 labels=None, tip=""):
        self.label, self.default, self.unit = label, default, unit
        self.lo, self.hi, self.dec, self.step = lo, hi, dec, step
        self.integer, self.choices, self.labels, self.tip = integer, choices, labels or {}, tip

    def choice_label(self, c):
        return self.labels.get(c, str(c))

    def show(self, v):
        if self.choices:
            return self.choice_label(v)
        if self.integer:
            return f"{int(v):,}" + (f" {self.unit}" if self.unit else "")
        return f"{v:g}" + (f" {self.unit}" if self.unit else "")


class Group:
    """A feature-tree item (and toolbar button): the values it edits and how the tree summarises them."""

    def __init__(self, key, label, icon, params, summary, toolbar=True, tip=None, note=None, widget=None, box=None,
                 reset=None, visible=None, label_for=None):
        self.key, self.label, self.icon, self.params, self.summary = key, label, icon, params, summary
        self.toolbar, self.tip, self.note, self.widget, self.box, self.reset = toolbar, tip, note, widget, box, reset
        self.visible = visible          # (p, key) -> bool: a value shown only when it applies (else always shown)
        self.label_for = label_for      # (p, key) -> str or None: a label that follows the choices (None: its own)


class View:
    """A 3-D result plot. shapes(k) gives the shapes of frame k (frames > 1: a time / phase slider). caption: what the
    picture is, who computed it and what it leaves out - shown under the plot choice (every actual view has one)."""

    def __init__(self, label, shapes, frames=0, frame_text=None, labels=None, start=None, caption="", fit=False):
        self.label, self.shapes, self.frames = label, shapes, frames
        self.frame_text, self.labels, self.start = frame_text, labels, start
        self.caption = caption
        self.fit = fit                   # a view of its own size: the camera re-fits when changing to or from it


class Graph:
    """A 2-D graph. plot(ax, k); series() -> [(name, (x, y), (x label, y label))] for the CSV export."""

    def __init__(self, label, plot, series=None, follows_frame=False):
        self.label, self.plot, self.follows_frame = label, plot, follows_frame
        self.series = series or (lambda: [])


# ======================================================================= drawing helpers
def bar_args(title):
    return dict(title=title, vertical=True, position_x=0.86, position_y=0.12, height=0.76, width=0.07, n_labels=7,
                fmt="%.4g", title_font_size=14, label_font_size=12, color="black")


def solid(name, mesh, color=STEEL, opacity=1.0, cap="solid", cap_color=None, in_bounds=True, smooth=True, **style):
    st = dict(color=color, smooth_shading=smooth, specular=0.3)
    if opacity < 1.0:
        st["opacity"] = opacity
    st.update(style)
    return {"name": name, "mesh": mesh, "style": st, "cap": cap, "cap_color": cap_color, "in_bounds": in_bounds}


def field(name, mesh, scalars, clim, title, cmap="jet", cap="field", bar=True, n_colors=None, in_bounds=True,
          log=False, **style):
    st = dict(scalars=scalars, cmap=cmap, clim=clim, show_scalar_bar=bar, scalar_bar_args=bar_args(title),
              smooth_shading=False)
    if n_colors:
        st["n_colors"] = n_colors
    if log:
        st["log_scale"] = True
    st.update(style)
    return {"name": name, "mesh": mesh, "style": st, "cap": cap, "in_bounds": in_bounds}


def line_shape(name, points, color=DARK, width=2.0, in_bounds=False, **style):
    m = pv.lines_from_points(np.asarray(points, float))
    st = dict(color=color, line_width=width)
    st.update(style)
    return {"name": name, "mesh": m, "style": st, "cap": None, "in_bounds": in_bounds}


def cylinder(center, direction, radius, height, res=96):
    return pv.Cylinder(center=center, direction=direction, radius=radius, height=height, resolution=res,
                       capping=True).triangulate()


def ring(center, direction, r_in, r_out, height, res=128):
    """Hollow cylinder (closed surface) centred at center, axis along direction."""
    d = np.asarray(direction, float)
    d = d / np.linalg.norm(d)
    c0 = np.asarray(center, float) - d * height / 2
    if r_in <= 0:
        return cylinder(center, direction, r_out, height, res)
    return pv.Disc(center=c0, inner=r_in, outer=r_out, normal=d, r_res=1, c_res=res).extrude(
        d * height, capping=True).triangulate().clean()


def box(x0, x1, y0, y1, z0, z1):
    return pv.Box(bounds=(x0, x1, y0, y1, z0, z1)).triangulate()


def sphere(center, r):
    return pv.Sphere(radius=r, center=center, theta_resolution=48, phi_resolution=48)


def arrow(start, direction, length, color=RED, name="arrow"):
    d = np.asarray(direction, float)
    d = d / np.linalg.norm(d)
    a = pv.Arrow(start=start, direction=d, scale=length, tip_length=0.25, tip_radius=0.08, shaft_radius=0.03)
    return solid(name, a, color=color, cap=None, in_bounds=False)


def solid_grid(x, y, z):
    """A hexahedral volume (unstructured grid) on the tensor grid x, y, z - for fields shown inside solids."""
    g = pv.RectilinearGrid(np.asarray(x, float), np.asarray(y, float), np.asarray(z, float))
    return g.cast_to_unstructured_grid()


def nice_range(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if not len(v):
        return (0.0, 1.0)
    lo, hi = float(v.min()), float(v.max())
    return (lo, hi if hi > lo else lo + 1e-12)


def ok_results(out):
    return [r for r in out.get("res", []) if "error" not in r]


def trace_lines(gx, gz, G, seeds, sgn, inside=None, steps=1500):
    """Field lines in the plane y = 0 through a sampled field G (nx, nz, 3): RK4 with unit steps of 0.6 grid cells,
    every line at once; a line stops at the plot's edge, where the field vanishes, or (after a few steps) where
    inside(q) says it re-entered a body. sgn: +1 follows the field, -1 goes against it."""
    from scipy.interpolate import RegularGridInterpolator
    bx = RegularGridInterpolator((gx, gz), np.nan_to_num(G[:, :, 0]), bounds_error=False, fill_value=0.0)
    bz = RegularGridInterpolator((gx, gz), np.nan_to_num(G[:, :, 2]), bounds_error=False, fill_value=0.0)
    sgn = np.asarray(sgn, float)[:, None]
    h = (gx[1] - gx[0]) * 0.6

    def f(q):
        v = np.c_[bx(q), bz(q)]
        nv = np.linalg.norm(v, axis=1, keepdims=True)
        return np.where(nv > 0, sgn * v / np.maximum(nv, 1e-300), 0.0)
    q = np.asarray(seeds, float).copy()
    paths = [[x.copy()] for x in q]
    alive = np.ones(len(q), bool)
    for step in range(steps):
        k1 = f(q)
        k2 = f(q + 0.5 * h * k1)
        k3 = f(q + 0.5 * h * k2)
        k4 = f(q + h * k3)
        q = q + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out_ = ~((gx[0] < q[:, 0]) & (q[:, 0] < gx[-1]) & (gz[0] < q[:, 1]) & (q[:, 1] < gz[-1]))
        stuck = ~np.any(k1, axis=1)
        back = inside(q) & (step > 5) if inside is not None else np.zeros(len(q), bool)
        for i_ in np.nonzero(alive)[0]:
            if not out_[i_] and not stuck[i_]:
                paths[i_].append(q[i_].copy())
        alive &= ~(out_ | stuck | back)
        if not alive.any():
            break
    return [np.c_[np.asarray(P_)[:, 0], np.zeros(len(P_)), np.asarray(P_)[:, 1]] for P_ in paths if len(P_) > 3]


def field_map_shapes(gx, gz, G, lines, title="|B| [gauss]"):
    """The colour map of |B| (gauss, log scale) on the plane y = 0 and its field lines, as shapes."""
    mag = np.linalg.norm(np.nan_to_num(G), axis=2) * 1e4
    grid_ = pv.RectilinearGrid(gx, np.array([0.0]), gz)
    vals = mag.reshape(len(gx), 1, len(gz)).ravel(order="F")
    grid_.point_data["B"] = np.maximum(vals, 1e-3)
    pos = vals[vals > 0]
    lo = max(float(np.percentile(pos, 2)) if len(pos) else 1e-3, 1e-3)
    hi = max(float(np.percentile(vals, 99.5)), lo * 10)
    sh = [field("map", grid_.extract_surface(), "B", (lo, hi), title, cmap="turbo", cap=None, log=True,
                in_bounds=False, opacity=0.95)]
    for i, L in enumerate(lines):
        sh.append(line_shape(f"fl{i}", L, color="#101010", width=2.4))
    return sh


# ======================================================================= base spec
class Spec:
    # shown under the table of results: what the Reference column holds, and how fine the calculation is (2026-12-25:
    # the user guide sent everybody to the Mesh Convergence Check, which only structural studies have)
    reference = "the exact or published answer for these values, where one is known"
    fineness = "This kind of study has no Mesh Convergence Check."
    key = ""
    title = ""
    short = ""
    icon = "settings"
    study_name = "Study 1"
    meta: dict = {}
    groups: list = []

    def defaults(self):
        return {k: m.default for k, m in self.meta.items()}

    def group(self, key):
        return next(g for g in self.groups if g.key == key)

    def validate(self, p):
        """Plain-language problems with the values ([] = fine)."""
        out = []
        for k, m in self.meta.items():
            if m.choices:
                if p[k] not in m.choices:
                    out.append(f"{m.label}: choose one of {', '.join(map(str, m.choices))}")
                continue
            v = p[k]
            if not (m.lo <= v <= m.hi):
                out.append(f"{m.label} must be between {m.lo:g} and {m.hi:g} {m.unit}".rstrip())
        return out + self.check(p)

    def check(self, p):
        return []

    def solver_list(self):
        """[(name, what it is)] - the solvers the Solvers panel lists."""
        return []

    def missing(self, disabled):
        return []

    def ready_text(self):
        return "Double-click an item of the tree (or use the toolbar) to change the model, then Run."

    def geometry(self, p):
        return []

    def camera(self):
        """(direction from the model to the camera, view-up) for a fresh view; None = isometric."""
        return None

    def solve(self, p, workdir, disabled, progress):
        raise NotImplementedError

    def views(self, p, out):
        return [View("Model", lambda k: self.geometry(p))]

    def graphs(self, p, out):
        return []


class SystemsSpec(Spec):
    """A domain of modules.systems.domains: its values, solvers and comparison come from there."""
    names = {}            # solver function name -> (display name, what it is)

    def __init__(self, ranges=None):
        dom = D.DOMAINS[self.key]
        self.dom = dom
        self.title = dom["title"]
        ranges = ranges or {}
        meta = {}
        for k, lab, v, unit in dom["params"]:
            r = dict(ranges.get(k, {}))
            integer = r.pop("integer", isinstance(v, int) and not isinstance(v, bool))
            r.setdefault("lo", 0.0)
            r.setdefault("hi", 1e9)
            r.setdefault("dec", 0 if integer else 3)
            meta[k] = Meta(lab, v, unit, integer=integer, **r)
        for k, opts in dom.get("choices", {}).items():
            meta[k] = Meta(k.capitalize(), dom.get("choice_defaults", {}).get(k, opts[0]), choices=list(opts),
                           **ranges.get(k, {}))
        self.meta = meta

    def solver_list(self):
        return [self.names.get(f.__name__, (f.__name__, ""))[:2] for f in self.dom["solvers"]]

    def solve(self, p, workdir, disabled, progress):
        skip = {f.__name__ for f in self.dom["solvers"] if self.names.get(f.__name__, (f.__name__,))[0] in disabled}
        progress("Running " + ", ".join(n for n, _ in self.solver_list() if n not in disabled) + " ...")
        status, res, rows = D.run(self.key, p, skip=skip)
        names = [r["name"] for r in res]
        # a solver that does not model this case (returned None) is left out of res: name each result by its own
        short = [self.names.get(r.get("_fn", ""), (r["name"],))[0] + (" (reference only)" if "_advisory" in r else "")
                 for r in res]
        worst = [sp / tol for _l, _v, sp, tol, _e in rows if sp is not None and tol]
        return {"status": status, "res": res, "rows": rows, "names": names, "short": short,
                "notes": self.notes(p, status, res),
                "detail": ", ".join(names) + (f"; largest difference / tolerance {max(worst):.2g}" if worst else "")}

    def notes(self, p, status, res):
        """Plain sentences under the verdict: what this result does not cover."""
        return []

    def bar_graph(self, out, key, label):
        """Graph: one output of every solver as bars, with the reference value if there is one."""
        def plot(ax, _k):
            rr = [r for r in ok_results(out) if r.get(key) is not None]
            ax.bar(range(len(rr)), [r[key] for r in rr], color=["#1f6fd1", "#e07b16", "#2e9d48", "#8a3fc4"][:len(rr)])
            ax.set_xticks(range(len(rr)))
            ax.set_xticklabels([r["name"] for r in rr], rotation=12, fontsize=8)
            ex = next((row[4] for row in out.get("rows", []) if row[0].startswith(D.DOMAINS[self.key]["outputs"][key][0])),
                      None)
            if ex is not None:
                ax.axhline(ex, color="black", ls="--", lw=1, label=f"reference {ex:.5g}")
            ax.set_ylabel(label)

        def series():
            rr = [r for r in ok_results(out) if r.get(key) is not None]
            return [(r["name"], ([0], [r[key]]), ("-", label)) for r in rr]
        return Graph(label + " by solver", plot, series)


# ======================================================================= rotor dynamics
class RotorSpec(SystemsSpec):
    key, short, icon, study_name = "rotor", "Rotor dynamics", "settings", "Rotor 1"
    names = {"rotor_ross": ("ROSS", "ROSS 3.0 rotor-dynamics package"),
             "rotor_beam": ("Beam FE (own)", "Independent beam finite elements with shear, rotary inertia and "
                                             "gyroscopic effects, written for this app")}

    def __init__(self):
        super().__init__({"L_m": dict(lo=0.01, hi=100, dec=4, step=0.1), "d_mm": dict(lo=0.1, hi=5000, dec=2),
                          "E_GPa": dict(lo=0.001, hi=2000, dec=3), "rho": dict(lo=1, hi=50000, dec=1, step=100),
                          "nu": dict(lo=0, hi=0.49, dec=3, step=0.01),
                          "disk_kg": dict(lo=0, hi=1e6, dec=3), "disk_d_mm": dict(lo=1, hi=1e5, dec=2),
                          "disk_w_mm": dict(lo=0, hi=1e5, dec=2, step=5),
                          "overhang_mm": dict(lo=0, hi=1e5, dec=1, step=10),
                          "bearing_kN_mm": dict(lo=0, hi=1e7, dec=3, step=1),
                          "speed_max_rpm": dict(lo=100, hi=1e6, dec=0, step=1000),
                          # (to 2026-12-25 up to 400: ROSS would have needed hours for it)
                          "elements": dict(lo=4, hi=100, integer=True)})
        self.groups = [
            Group("shaft", "Shaft", "body", ["L_m", "d_mm"],
                  lambda p: f"Ø{p['d_mm']:g} mm, {p['L_m'] * 1000:g} mm long"),
            Group("material", "Material", "material", ["E_GPa", "nu", "rho"],
                  lambda p: f"E {p['E_GPa']:g} GPa, density {p['rho']:g} kg/m³"),
            Group("disk", "Disk", "contact", ["disk_kg", "disk_d_mm", "disk_w_mm", "overhang_mm"],
                  lambda p: "none" if p["disk_kg"] <= 0 else
                  f"{p['disk_kg']:g} kg, Ø{p['disk_d_mm']:g} x {self._disk_t(p):.3g} mm, " +
                  ("at mid-span" if p.get("overhang_mm", 0) <= 0 else f"overhung {p['overhang_mm']:g} mm"),
                  note="One rigid disk. Its thickness counts: the spin steadies a thick disk less, so an overhung "
                       "thick disk has a lower critical speed. Thickness 0: worked out from the mass, the diameter and "
                       "the shaft's density. Overhang 0: the disk sits half way between the bearings; otherwise the "
                       "second bearing moves in by the overhang and the middle of the disk sits at the free end of the "
                       "shaft. Mass 0 = no disk."),
            Group("bearings", "Bearings", "fixture", ["bearing_kN_mm"],
                  lambda p: "rigid (pinned)" if p.get("bearing_kN_mm", 0) <= 0 else
                  f"{p['bearing_kN_mm']:g} kN/mm each, both directions",
                  note="Two bearings, at the left end and at the shaft length minus the overhang, with the same "
                       "stiffness sideways in both directions (0 = rigid: pinned). If yours are softer in one "
                       "direction, run the study with the softer and with the stiffer value: the first two critical "
                       "speeds of your machine lie between the backward one of the softer run and the forward one of the "
                       "stiffer run. Damping, oil-film and seal forces are not modelled."),
            Group("speed", "Speed", "velocity", ["speed_max_rpm"],
                  lambda p: f"0 to {p['speed_max_rpm']:g} rpm",
                  note="The whirl frequencies are computed from rest up to this speed (Campbell diagram); a "
                       "critical speed is where a forward whirl frequency equals the running speed. The first critical "
                       "speeds are given even when they lie above it."),
            Group("mesh", "Mesh", "mesh", ["elements"], lambda p: f"{int(p['elements'])} beam elements",
                  note="20 is enough for these shafts; more only takes longer."),
        ]

    def check(self, p):
        out = []
        ov = p.get("overhang_mm", 0.0)
        span = p["L_m"] * 1000 - ov
        if ov > 900 * p["L_m"]:
            out.append("The overhang must be shorter than 90 % of the shaft.")
        elif span < 2 * p["d_mm"]:
            # (until 2026-12-25 only the whole shaft was looked at: two bearings half a diameter apart were accepted)
            out.append("The bearings are less than two shaft diameters apart - that is a block, not a shaft: the beam "
                       "models do not apply. Use a solid model (natural frequencies) for it.")
        if p["disk_kg"] > 0 and p["disk_d_mm"] <= p["d_mm"]:
            out.append("The disk must be larger than the shaft.")
        elif p["disk_kg"] > 0:
            t = self._disk_t(p)
            own = "" if p.get("disk_w_mm", 0) > 0 else (
                " (worked out from its mass, its diameter and the shaft's density: type the real thickness if it is "
                "made of something else)")
            if t / 2 >= (ov if ov > 0 else span / 2):
                out.append(f"A disk {t:.4g} mm thick{own} reaches the bearing: there is no room for it.")
            dens = p["disk_kg"] / (math.pi / 4 * (p["disk_d_mm"] ** 2 - p["d_mm"] ** 2) * t) * 1e9
            if dens > 22600:                           # osmium, the densest metal
                out.append(f"A disk of this mass and size would weigh {dens:,.0f} kg/m³, more than any metal: its "
                           "thickness, its diameter or its mass is wrong.")
        return out

    def solve(self, p, workdir, disabled, progress):
        out = super().solve(p, workdir, disabled, progress)
        out["notes"] = self._notes(p, out)
        return out

    def _notes(self, p, out):
        """What the critical speeds mean for the machine and what to do. (Until 2026-12-25 a critical speed just above
        the sweep was not mentioned at all: the table simply had no such line.)"""
        rr = [r for r in ok_results(out) if r.get("Nc1")]
        if not rr:
            return []
        top = p["speed_max_rpm"]
        r = min(rr, key=lambda x: x["Nc1"])
        nc, n2 = r["Nc1"], r.get("Nc2")
        # NASA SP-8101 (1972), Liquid rocket engine turbopump shafts and couplings, 3.2.1.2.1, p. 79: the lowest
        # critical speed "should be no lower than 125 percent of the normal operating speed"; one that is passed on the
        # way up must be "no higher than 85 percent of the lowest steady-state operating speed"
        slow, fast = f"below {nc / 1.25:,.0f} rpm", f"above {nc / 0.85:,.0f} rpm"
        if nc > 1.25 * top:
            t = (f"No critical speed up to your highest speed of {top:,.0f} rpm: the first one lies at {nc:,.0f} rpm, "
                 f"{100 * (nc / top - 1):.0f} % above it.")
        elif nc > top:
            t = (f"The first critical speed, {nc:,.0f} rpm, lies only {100 * (nc / top - 1):.0f} % above your highest "
                 f"speed. NASA's design rule (SP-8101) asks for 25 %: run {slow}, or make the shaft thicker or shorter.")
        else:
            t = (f"The first critical speed, {nc:,.0f} rpm, lies inside your speed range: there even a well-balanced "
                 f"shaft bends and shakes strongly. NASA's design rule (SP-8101) is to run {slow}, or to pass it quickly "
                 f"and run {fast}" + (f", away from the next one at {n2:,.0f} rpm." if n2 else "."))
        return [t, "The study finds the speeds at which the shaft shakes, not how strongly: unbalance, bearing damping "
                   "and oil-film forces are not in it."]

    def _bearing_x(self, p):
        return [0.0, (p["L_m"] * 1000 - max(p.get("overhang_mm", 0.0), 0.0))]

    def _disk_x(self, p):
        xb = self._bearing_x(p)[1]
        return xb / 2 if p.get("overhang_mm", 0.0) <= 0 else p["L_m"] * 1000

    def _disk_t(self, p):
        """Thickness in mm, the one the solvers use (until 2026-12-25 the picture had its own)."""
        from ..modules.systems.rotor import disk_width
        return disk_width(p) * 1000

    def geometry(self, p, deflect=None, scale=0.0, ghost=False, amp=None):
        L, d = p["L_m"] * 1000, p["d_mm"]
        sh = []
        if deflect is None:
            sh.append(solid("shaft", cylinder((L / 2, 0, 0), (1, 0, 0), d / 2, L), STEEL))
        else:
            x, w = deflect
            pts = np.c_[x, w * scale, np.zeros_like(x)]
            tube = pv.Spline(pts, max(len(x) * 4, 60)).tube(radius=d / 2, n_sides=36, capping=True)
            # the colour: the centreline's deflection at each surface point's place along the shaft (the mode is
            # normalised to 1) times the part of the full swing (amp) shown - review 2026-12-24: |y| of the tube's
            # surface held the radius, so the straight shaft at phase 0 / 180 showed the maximum everywhere
            frac = abs(scale) / amp if amp else 1.0
            tube.point_data["Deflection"] = np.abs(np.interp(np.asarray(tube.points)[:, 0], x, w)) * frac
            sh.append(field("shaft", tube, "Deflection", (0, 1), "Relative deflection", cap="solid"))
            sh.append(solid("shaft_rest", cylinder((L / 2, 0, 0), (1, 0, 0), d / 2, L), STEEL, opacity=0.12,
                            cap=None))
        if p["disk_kg"] > 0:
            t = max(self._disk_t(p), 1e-3 * p["disk_d_mm"])
            xd = self._disk_x(p)
            yc = 0.0 if deflect is None else float(np.interp(xd, deflect[0], deflect[1])) * scale
            sh.append(solid("disk", cylinder((xd, yc, 0), (1, 0, 0), p["disk_d_mm"] / 2, t), "#8f9aa6"))
        hb = max(1.4 * d, 0.02 * L)
        for i, xb in enumerate(self._bearing_x(p)):
            sh.append(solid(f"bearing{i}", box(xb - 0.6 * d, xb + 0.6 * d, -hb, hb, -hb, hb), DARK, opacity=0.85))
            sh.append(solid(f"base{i}", box(xb - 0.9 * d, xb + 0.9 * d, -1.6 * hb, 1.6 * hb, -2.4 * hb, -hb), "#5d6875"))
        return sh

    def views(self, p, out):
        rb = next((r for r in ok_results(out) if "_modes" in r), None)
        vs = [View("Model", lambda k: self.geometry(p))]
        if rb is None:
            return vs
        m = rb["_modes"]
        x = np.asarray(m["x_m"]) * 1000
        for i in range(min(2, len(m["shapes"]))):
            sh = np.asarray(m["shapes"][i])
            f = float(m["f"][i])
            amp = 0.08 * p["L_m"] * 1000
            n = 24

            def shapes(k, sh=sh, n=n, amp=amp):
                return self.geometry(p, deflect=(x, sh), scale=amp * math.sin(2 * math.pi * k / n), amp=amp)
            vs.append(View(f"Mode {i + 1} shape: {f:.4g} Hz (beam FE; deflection exaggerated)", shapes, frames=n,
                           start=n // 4, frame_text=lambda k, n=n: f"phase {360 * k / n:.0f}°"))
        return vs

    def graphs(self, p, out):
        gs = []
        rb = next((r for r in ok_results(out) if "_modes" in r), None)
        if rb is not None:
            m = rb["_modes"]

            def plot(ax, _k):
                for i, sh in enumerate(m["shapes"]):
                    ax.plot(np.asarray(m["x_m"]) * 1000, sh, label=f"mode {i + 1}: {m['f'][i]:.4g} Hz")
                ax.set_xlabel("x along the shaft [mm]")
                ax.set_ylabel("relative deflection")
                ax.set_title("Mode shapes (beam FE)")

            def series():
                return [(f"mode {i + 1}", (np.asarray(m["x_m"]) * 1000, sh), ("x [mm]", "relative deflection"))
                        for i, sh in enumerate(m["shapes"])]
            gs.append(Graph("Mode shapes", plot, series))
        camps = [(r["name"], r["_campbell"]) for r in ok_results(out) if "_campbell" in r]
        if camps:
            def plot_c(ax, _k):
                styles = ("-", "--")
                for j, (nm, c) in enumerate(camps):
                    rpm = np.asarray(c["rpm"])
                    for k in range(np.asarray(c["forward_hz"]).shape[1]):
                        ax.plot(rpm, np.asarray(c["forward_hz"])[:, k], styles[j % 2], color="#1f6fd1", lw=1.2,
                                label=f"{nm}: forward whirl" if k == 0 else None)
                    for k in range(np.asarray(c["backward_hz"]).shape[1]):
                        ax.plot(rpm, np.asarray(c["backward_hz"])[:, k], styles[j % 2], color="#e07b16", lw=1.2,
                                label=f"{nm}: backward whirl" if k == 0 else None)
                    for cr in c["critical_rpm"]:
                        ax.plot([cr], [cr / 60.0], "o", color="#c62828", ms=6,
                                label="critical speed" if j == 0 and cr == c["critical_rpm"][0] else None)
                rpm = np.asarray(camps[0][1]["rpm"])
                ax.plot(rpm, rpm / 60.0, ":", color="black", lw=1, label="running speed (1x)")
                top = max(float(np.nanmax(np.asarray(camps[0][1]["forward_hz"])[:, :2])), float(rpm.max() / 60.0))
                ax.set_ylim(0, 1.15 * top)
                ax.set_xlabel("Speed [rpm]")
                ax.set_ylabel("Whirl frequency [Hz]")
                ax.set_title("Campbell diagram (solid / dashed: the two solvers)")

            def series_c():
                s = []
                for nm, c in camps:
                    for k in range(np.asarray(c["forward_hz"]).shape[1]):
                        s.append((f"{nm} forward {k + 1}", (np.asarray(c["rpm"]), np.asarray(c["forward_hz"])[:, k]),
                                  ("speed [rpm]", "frequency [Hz]")))
                    for k in range(np.asarray(c["backward_hz"]).shape[1]):
                        s.append((f"{nm} backward {k + 1}", (np.asarray(c["rpm"]), np.asarray(c["backward_hz"])[:, k]),
                                  ("speed [rpm]", "frequency [Hz]")))
                return s
            gs.insert(0, Graph("Campbell diagram", plot_c, series_c))
        gs.append(self.bar_graph(out, "f1", "First bending frequency at rest [Hz]"))
        gs.append(self.bar_graph(out, "f2", "Second bending frequency at rest [Hz]"))
        return gs


# ======================================================================= combustion
class CombustionSpec(SystemsSpec):
    key, short, icon, study_name = "combustion", "Combustion", "flame", "Flame 1"
    names = {"comb_gibbs": ("Cantera (gibbs)", "Cantera equilibrium, Gibbs minimisation solver"),
             "comb_vcs": ("Cantera (vcs)", "Cantera equilibrium, VCS solver - and the 1-D freely propagating flame "
                                           "for the flame speed"),
             "comb_cea": ("NASA CEA", "NASA Chemical Equilibrium with Applications (open-source release): an "
                                      "independent equilibrium code with NASA's thermodynamic data - checks the "
                                      "flame temperature")}
    LX, HW = 30.0, 5.0              # the 1-D flame domain: 30 mm long (Cantera FreeFlame width 0.03 m)

    def __init__(self):
        super().__init__({"phi": dict(lo=0.3, hi=3.0, dec=3, step=0.05), "T0_K": dict(lo=200, hi=1200, dec=1, step=10),
                          "P_atm": dict(lo=0.05, hi=100, dec=3, step=0.1),
                          "flame_speed": dict(lo=0, hi=1, integer=True)})
        self.meta["flame_speed"] = Meta("Calculation", 1, choices=[1, 0],
                                        labels={1: "Equilibrium and the laminar flame (flame speed, profiles)",
                                                0: "Equilibrium only (adiabatic flame temperature)"})
        self.meta["fuel"].label = "Fuel"
        self.meta["fuel"].labels = {"CH4": "Methane CH4", "H2": "Hydrogen H2", "C3H8": "Propane C3H8",
                                    "C2H6": "Ethane C2H6"}
        self.groups = [
            Group("mixture", "Mixture", "flame", ["fuel", "phi"],
                  lambda p: f"{p['fuel']} / air, equivalence ratio {p['phi']:g}",
                  note="Premixed fuel and air (21 % O2, 79 % N2 by volume); equivalence ratio 1 = stoichiometric."),
            Group("state", "Initial state", "settings", ["T0_K", "P_atm"],
                  lambda p: f"{p['T0_K']:g} K, {p['P_atm']:g} atm"),
            Group("calc", "Calculation", "graph", ["flame_speed"],
                  lambda p: "equilibrium + laminar flame" if int(p["flame_speed"]) else "equilibrium only",
                  note="Chemistry: GRI-Mech 3.0 (Cantera); the flame temperature is checked by NASA CEA, an "
                       "independent equilibrium code. The flame is a 1-D freely propagating premixed flame in a "
                       "30 mm domain (Cantera FreeFlame, not cross-checked); the 3-D view shows that domain as a duct."),
        ]

    def geometry(self, p, prof=None, key="T", length=None):
        L, h = (length or self.LX), self.HW
        sh = [solid("duct", box(0, L, -h - 0.6, h + 0.6, -h - 0.6, h + 0.6), GLASS, opacity=0.18, cap=None)]
        if prof is None:
            sh.append(solid("gas", box(0, L, -h, h, -h, h), "#a9d4f5", opacity=0.75, cap_color="#a9d4f5"))
            sh.append(arrow((-12, 0, 0), (1, 0, 0), 10, "#1f6fd1", "inflow"))
        return sh

    def views(self, p, out):
        r = next((x for x in ok_results(out) if "_profile" in x), None)
        tad = next((x.get("Tad") for x in ok_results(out) if x.get("Tad")), None)
        vs = []
        L, h = self.LX, self.HW
        if r is not None:
            pr = r["_profile"]
            xs = np.asarray(pr["x_mm"], float)
            g = solid_grid(xs, np.linspace(-h, h, 3), np.linspace(-h, h, 3))
            X = np.asarray(g.points)[:, 0]
            for key, lab, title in (("T", "Temperature", "Temperature [K]"), ("hrr", "Heat release rate",
                                                                               "Heat release [W/m³]"),
                                    ("u", "Gas velocity", "Velocity [m/s]")) + tuple(
                    (k, "Mole fraction " + k[2:], "Mole fraction " + k[2:]) for k in pr if k.startswith("X_")):
                vals = np.interp(X, xs, np.asarray(pr[key], float))
                gg = g.copy()
                gg.point_data[key] = vals

                def shapes(_k, gg=gg, key=key, title=title, vals=vals, xl=float(xs.max())):
                    # Cantera widens the domain when the flame needs it: the duct follows the computed domain
                    return self.geometry(p, prof=True, length=xl) + [field("gas", gg, key, nice_range(vals), title)]
                vs.append(View(f"{lab} across the flame (Cantera FreeFlame)", shapes))
        elif tad:
            g = solid_grid(np.linspace(0, L, 61), np.linspace(-h, h, 3), np.linspace(-h, h, 3))
            T = np.where(np.asarray(g.points)[:, 0] < L / 2, p["T0_K"], tad)
            g.point_data["T"] = T

            def shapes(_k):
                return self.geometry(p, prof=True) + [field("gas", g, "T", (p["T0_K"], tad), "Temperature [K]")]
            vs.append(View("Fresh mixture and burnt gas at equilibrium (no flame computed)", shapes))
        return vs or [View("Model", lambda k: self.geometry(p))]

    def graphs(self, p, out):
        gs = []
        r = next((x for x in ok_results(out) if "_profile" in x), None)
        if r is not None:
            pr = r["_profile"]

            def plot_t(ax, _k):
                ax.plot(pr["x_mm"], pr["T"], color="#d23a3a", label="temperature [K]")
                ax.set_xlabel("x [mm]")
                ax.set_ylabel("temperature [K]")
                a2 = ax.twinx()
                a2.plot(pr["x_mm"], pr["u"], color="#1f6fd1", ls="--", label="velocity [m/s]")
                a2.set_ylabel("gas velocity [m/s]", color="#1f6fd1")
                ax.set_title(f"Laminar flame speed {r['SL']:.4g} m/s")

            def plot_x(ax, _k):
                for k in pr:
                    if k.startswith("X_"):
                        ax.plot(pr["x_mm"], pr[k], label=k[2:])
                ax.set_xlabel("x [mm]")
                ax.set_ylabel("mole fraction")
            gs.append(Graph("Temperature and velocity across the flame", plot_t,
                            lambda: [("temperature", (pr["x_mm"], pr["T"]), ("x [mm]", "T [K]")),
                                     ("velocity", (pr["x_mm"], pr["u"]), ("x [mm]", "u [m/s]"))]))
            gs.append(Graph("Species across the flame", plot_x,
                            lambda: [(k[2:], (pr["x_mm"], pr[k]), ("x [mm]", "mole fraction"))
                                     for k in pr if k.startswith("X_")]))
        gs.append(self.bar_graph(out, "Tad", "Adiabatic flame temperature [K]"))
        return gs


# ======================================================================= batteries
class BatterySpec(SystemsSpec):
    key, short, icon, study_name = "battery", "Battery", "settings", "Cell 1"
    names = {"batt_dfn": ("PyBaMM DFN", "Doyle-Fuller-Newman model (PyBaMM)"),
             "batt_battmo": ("BattMo", "BattMo.jl (SINTEF): the same Doyle-Fuller-Newman (P2D) model in an independent "
                                       "code, written in Julia - the second solver (Windows solver pack)"),
             "batt_spme": ("PyBaMM SPMe", "Single-particle model with electrolyte (PyBaMM): a reduced model, shown "
                                          "for reference only")}
    D_MM, H_MM = 21.0, 70.0          # 21700 format: 21 mm diameter, 70 mm long

    def __init__(self):
        super().__init__({"SOC0": dict(lo=5.0, hi=100.0, dec=1, step=5.0,
                                       tip="100 %: as a charger leaves the cell, 4.18 V at rest; 0 %: 2.5 V at rest"),
                          "C_rate": dict(lo=0.05, hi=5.0, dec=3, step=0.1,
                                         tip="1C = 5 A, the current that empties the cell in about an hour"),
                          "V_cut": dict(lo=2.5, hi=4.0, dec=3, step=0.05)})
        self.groups = [
            Group("cell", "Cell", "body", [], lambda p: "LG M50 21700, 5 Ah nominal (Chen 2020 parameters)",
                  toolbar=False,
                  note="This study knows one cell only, a new LG M50: do not use its results for another cell or for "
                       "an aged one. The cell's parameters come from Chen et al. 2020 (PyBaMM set 'Chen2020'). "
                       "Two independent codes solve the same Doyle-Fuller-Newman model of it: PyBaMM and "
                       "BattMo.jl (SINTEF), which is given PyBaMM's values and initial state; PyBaMM's simpler SPMe "
                       "model is shown for reference. Both compute through the electrode thickness (1-D: 20 cells per "
                       "electrode and separator, 40 per particle up to 1C and 80 above); the 3-D view colours the whole "
                       "cell by its state of charge - no variation along the cell is computed."),
            Group("discharge", "Discharge", "graph", ["SOC0", "C_rate", "V_cut"],
                  lambda p: f"from {p['SOC0']:g} % charge, {p['C_rate']:g} C until {p['V_cut']:g} V",
                  note=f"Up to {D.BATT_MAX_RATE:g}C. The calculation holds the cell at 25 °C, but a real cell heats "
                       "up: in published tests in 25 °C air this cell's surface reached 29 to 35 °C at 0.5C, 34 to "
                       "46 °C at 1C and 52 to 58 °C at 1.5C to 2C. The maker allows 60 °C and 7.3 A (about 1.45C) in "
                       "steady use. Check the cooling before you discharge a real cell faster than 1C."),
        ]

    def check(self, p):
        # refused here and not only by the field's range, so that the reason can be read (2026-12-25)
        if p["C_rate"] > D.BATT_MAX_RATE + 1e-9:
            top = f"{D.BATT_MAX_RATE:g}C"
            return [f"Discharge rate: {p['C_rate']:g}C is too fast for this study. Above {top} the second solver can "
                    "stop early, and a real cell gets too hot for a calculation at 25 °C. "
                    f"Enter {top} ({D.BATT_MAX_RATE * D.BATT_1C:g} A) or less."]
        return []

    def notes(self, p, status, res):
        return D.batt_notes(p, status, res)

    def ready_text(self):
        """BattMo needs the Windows solver pack: without it the study still runs, on PyBaMM alone, and its result is
        marked not cross-checked (the results banner says why) - said here before the run too."""
        from ..modules.systems import battmo_jl
        txt = super().ready_text()
        if not battmo_jl.available():
            txt += (" BattMo, the second solver, is not installed (Help > Install the Windows solver pack adds Julia "
                    "and BattMo.jl): the result will be PyBaMM's alone - not cross-checked.")
        return txt

    def geometry(self, p, soc=None):
        r, H = self.D_MM / 2, self.H_MM
        sh = [solid("can", cylinder((0, 0, H / 2), (0, 0, 1), r, H), STEEL)]
        sleeve = ring((0, 0, H / 2), (0, 0, 1), r, r + 0.25, H - 6)
        if soc is None:
            sh.append(solid("sleeve", sleeve, "#2a5db0", cap="solid"))
        else:
            sleeve.point_data["SOC"] = np.full(sleeve.n_points, 100.0 * soc)
            sh.append(field("sleeve", sleeve, "SOC", (0, 100), "State of charge [%]", cmap="RdYlGn", cap="solid"))
        sh.append(solid("terminal", cylinder((0, 0, H + 0.6), (0, 0, 1), 3.5, 1.2), "#d9dde2"))
        return sh

    def views(self, p, out):
        rr = [x for x in ok_results(out) if "_series" in x]
        vs = [View("Model", lambda k: self.geometry(p))]
        for r in rr:
            s = r["_series"]
            Q, V, t = (np.asarray(s[k], float) for k in ("Q_Ah", "V", "t_h"))
            qn = float(s.get("cell_Ah") or s.get("nominal_Ah") or 0) or max(float(Q[-1]), 1e-12)    # 0 to 100 % charge
            n = 60
            ks = np.linspace(0, len(t) - 1, n).round().astype(int)

            def shapes(k, Q=Q, ks=ks, qn=qn):
                # from the initial state of charge, not from full (found 2026-12-13: SOC0 50 % showed 100 % at t = 0)
                return self.geometry(p, soc=min(max(float(p.get("SOC0", 100.0)) / 100.0 - Q[ks[k]] / qn, 0.0), 1.0))

            def text(k, t=t, V=V, Q=Q, ks=ks, qn=qn):
                i = ks[k]
                left = float(p.get("SOC0", 100.0)) - 100.0 * Q[i] / qn
                return (f"t = {t[i] * 60:.4g} min, voltage {V[i]:.4g} V, {Q[i]:.4g} Ah taken out, "
                        f"{max(left, 0.0):.0f} % charge left")
            vs.append(View(f"State of charge during the discharge ({r['name']})", shapes, frames=n,
                           frame_text=text, start=n - 1))
        return vs

    @staticmethod
    def _style(r):
        """Full models solid, the reference-only model dashed."""
        return dict(ls="--", lw=1.1, alpha=0.8) if "_advisory" in r else dict(ls="-", lw=1.6)

    def graphs(self, p, out):
        rr = [x for x in ok_results(out) if "_series" in x]

        def plot_q(ax, _k):
            for r in rr:
                ax.plot(r["_series"]["Q_Ah"], r["_series"]["V"], label=r["name"], **self._style(r))
            ax.set_xlabel("discharged capacity [Ah]")
            ax.set_ylabel("voltage [V]")

        def plot_t(ax, _k):
            for r in rr:
                ax.plot(np.asarray(r["_series"]["t_h"]) * 60, r["_series"]["V"], label=r["name"], **self._style(r))
            ax.set_xlabel("time [min]")
            ax.set_ylabel("voltage [V]")
        gs = [Graph("Voltage vs discharged capacity", plot_q,
                    lambda: [(r["name"], (r["_series"]["Q_Ah"], r["_series"]["V"]), ("Q [Ah]", "V [V]")) for r in rr]),
              Graph("Voltage vs time", plot_t,
                    lambda: [(r["name"], (np.asarray(r["_series"]["t_h"]) * 60, r["_series"]["V"]),
                              ("t [min]", "V [V]")) for r in rr])]
        ref = next((r for r in rr if r.get("_fn") == "batt_dfn"), None)
        others = [r for r in rr if r is not ref]
        if ref is not None and others:
            def diff(r):
                a, b = ref["_series"], r["_series"]
                Qa, Va, Qb, Vb = (np.asarray(x, float) for x in (a["Q_Ah"], a["V"], b["Q_Ah"], b["V"]))
                q = np.linspace(max(Qa[0], Qb[0]), min(Qa[-1], Qb[-1]), 1500)
                return q, 1000.0 * (np.interp(q, Qb, Vb) - np.interp(q, Qa, Va))

            def plot_d(ax, _k):
                for r in others:
                    q, d = diff(r)
                    ax.plot(q, d, label=f"{r['name']} - PyBaMM DFN", **self._style(r))
                q_end = D.BATT_CURVE_FRACTION * min(float(np.asarray(r["_series"]["Q_Ah"])[-1]) for r in [ref] + others)
                ax.axvline(q_end, color="#555555", ls=":", lw=1, label=f"{round(100 * D.BATT_CURVE_FRACTION)} % of the "
                                                                       "discharge (scored up to here)")
                tol = D.BATT_CURVE_TOL_MV
                ax.axhspan(-tol, tol, color="#1e7d32", alpha=0.08, label=f"tolerance ±{tol:g} mV")
                lo, hi = ax.get_ylim()
                ax.set_ylim(max(lo, -8 * tol), min(hi, 8 * tol))
                ax.set_xlabel("discharged capacity [Ah]")
                ax.set_ylabel("voltage difference [mV]")
                ax.set_title("Difference from PyBaMM DFN (same capacity)")
            gs.append(Graph("Voltage difference between the solvers", plot_d,
                            lambda: [(f"{r['name']} - PyBaMM DFN", diff(r), ("Q [Ah]", "dV [mV]")) for r in others]))
        return gs


# ======================================================================= mechanisms (pendulum)
class PendulumSpec(SystemsSpec):
    key, short, icon, study_name = "multibody", "Mechanism", "settings", "Mechanism 1"
    names = {"mb_exudyn": ("Exudyn", "Exudyn multibody code: mass point on a distance constraint"),
             "mb_scipy": ("SciPy ODE", "The pendulum's equation of motion integrated with SciPy (independent)")}

    def __init__(self):
        super().__init__({"L_m": dict(lo=0.001, hi=1000, dec=4, step=0.1), "theta0_deg": dict(lo=0.5, hi=179, dec=2)})
        self.groups = [
            Group("pendulum", "Pendulum", "body", ["L_m"],
                  lambda p: f"{p['L_m'] * 1000:g} mm long, point mass on a rigid massless link"),
            Group("release", "Release", "load", ["theta0_deg"],
                  lambda p: f"from rest at {p['theta0_deg']:g}° from the vertical"),
            Group("gravity", "Gravity", "load", [], lambda p: "9.81 m/s², downward (-Z)", toolbar=False,
                  note="Standard gravity 9.81 m/s² along -Z. No friction or air drag."),
        ]

    def geometry(self, p, theta=None, ghost=True):
        L = p["L_m"] * 1000
        th = math.radians(p["theta0_deg"] if theta is None else theta)
        bob = np.array([L * math.sin(th), 0.0, -L * math.cos(th)])
        rb = 0.06 * L
        sh = [solid("support", box(-0.12 * L, 0.12 * L, -0.05 * L, 0.05 * L, 0.04 * L, 0.09 * L), "#5d6875"),
              solid("pin", cylinder((0, 0, 0), (0, 1, 0), 0.02 * L, 0.12 * L), DARK)]
        u = bob / np.linalg.norm(bob)
        sh.append(solid("link", cylinder(bob / 2, u, 0.008 * L, L), STEEL))
        sh.append(solid("bob", sphere(bob, rb), "#c8773a"))
        a = np.radians(np.linspace(-p["theta0_deg"], p["theta0_deg"], 90))
        sh.append(line_shape("path", np.c_[L * np.sin(a), np.zeros_like(a), -L * np.cos(a)], color="#8a94a0", width=1.5))
        return sh

    def views(self, p, out):
        r = next((x for x in ok_results(out) if x.get("_plot") and "SciPy" in x["name"]), None)
        vs = [View("Model", lambda k: self.geometry(p))]
        if r is not None:
            t, ang = (np.asarray(v, float) for v in r["_plot"][:2])
            T = r.get("period") or t[-1]
            n = 72
            tk = np.linspace(0, T, n, endpoint=False)
            thk = np.interp(tk, t, ang)
            vs.append(View("Motion over one period (SciPy)", lambda k: self.geometry(p, theta=float(thk[k])), frames=n,
                           start=0, frame_text=lambda k: f"t = {tk[k]:.4g} s, angle {thk[k]:.4g}°"))
        return vs

    def graphs(self, p, out):
        rr = [x for x in ok_results(out) if x.get("_plot")]

        def plot(ax, _k):
            for r in rr:
                ax.plot(r["_plot"][0], r["_plot"][1], label=r["name"])
            ax.set_xlabel("time [s]")
            ax.set_ylabel("angle from the vertical [°]")
        return [Graph("Swing angle vs time", plot,
                      lambda: [(r["name"], (r["_plot"][0], r["_plot"][1]), ("t [s]", "angle [deg]")) for r in rr]),
                self.bar_graph(out, "period", "Period [s]")]


# ======================================================================= optimisation (cantilever)
class OptimiseSpec(SystemsSpec):
    key, short, icon, study_name = "optimise", "Design optimisation", "graph", "Optimisation 1"
    reference = "the best section of the same beam formulas, worked out directly without an optimiser"
    fineness = "Beam formulas, no mesh: there is nothing to refine."
    names = {"opt_scipy": ("SciPy SLSQP", "Gradient-based optimiser (SciPy SLSQP), several starts"),
             "opt_pymoo": ("pymoo GA", "Genetic algorithm (pymoo) with a local polish - an independent method")}

    def __init__(self):
        rng = dict(lo=0.001, hi=1e6, dec=3)
        super().__init__({"F_N": dict(lo=0.001, hi=1e9, dec=3), "L_mm": dict(lo=1, hi=1e6, dec=2),
                          # E: three decimals, or the field rounds its minimum 0.001 to 0 (check divided by it)
                          "E_GPa": dict(lo=0.001, hi=2000, dec=3), "S_MPa": dict(lo=0.001, hi=1e5, dec=3),
                          "dmax_mm": dict(lo=1e-4, hi=1e5, dec=4), "bmin": rng, "bmax": rng, "hmin": rng, "hmax": rng,
                          "nu": dict(lo=0.0, hi=0.49, dec=3, step=0.01),
                          "SF_side": dict(lo=1.0, hi=100.0, dec=2, step=0.1,
                                          tip="2: the perfect beam would tip over sideways at twice the load")})
        self.meta["S_MPa"].tip = "The yield strength of the material divided by your safety factor"
        self.groups = [
            Group("load", "Load", "load", ["F_N", "L_mm"],
                  lambda p: f"{p['F_N']:g} N at the tip of a {p['L_mm']:g} mm cantilever"),
            Group("material", "Material", "material", ["E_GPa", "nu"],
                  lambda p: f"E {p['E_GPa']:g} GPa, Poisson's ratio {p['nu']:g}",
                  note="For example aluminium 70 GPa and 0.33, steel 210 GPa and 0.3."),
            Group("limits", "Constraints", "warning", ["S_MPa", "dmax_mm", "SF_side"],
                  lambda p: f"stress ≤ {p['S_MPa']:g} MPa, deflection ≤ {p['dmax_mm']:g} mm, sideways buckling at "
                            f"{p['SF_side']:g} x load",
                  note="A thin, high beam tips over sideways long before the material yields. The safety against it is "
                       "there because no real beam is perfectly straight and no wall perfectly stiff."),
            Group("space", "Design space", "graph", ["bmin", "bmax", "hmin", "hmax"],
                  lambda p: f"width {p['bmin']:g}-{p['bmax']:g} mm, height {p['hmin']:g}-{p['hmax']:g} mm",
                  note="Goal: the lightest solid rectangular section (least area). The model shows the largest "
                       "section, where the optimisers start. The formulas are those of a slender beam: width and "
                       "height may be at most half the length."),
        ]

    def check(self, p):
        out = []
        if p["bmin"] >= p["bmax"]:
            out.append("Width: the minimum must be below the maximum.")
        if p["hmin"] >= p["hmax"]:
            out.append("Height: the minimum must be below the maximum.")
        L, b, h = p["L_mm"], p["bmax"], p["hmax"]
        if min(p["E_GPa"], p["F_N"], L, b, h, p["bmin"], p["hmin"]) <= 0:
            out.append("Load, length, Young's modulus, width and height must be above zero.")
        if out:
            return out
        for k, name in (("bmax", "Width max"), ("hmax", "Height max")):
            if p[k] > 0.5 * L + 1e-9:           # (2026-12-25: a beam as high as long was calculated like any other)
                out.append(f"{name}: {p[k]:g} mm is more than half the length of {L:g} mm. The formulas of this study "
                           f"hold for slender beams. Enter {0.5 * L:g} mm or less, or use a Static study.")
        if not out:
            v = D.cant_values(p, b, h)                    # the largest section keeps every limit best
            over = []
            if v["stress"] > p["S_MPa"]:
                over.append(f"the bending stress is {v['stress']:.4g} MPa, allowed are {p['S_MPa']:g} MPa")
            if v["defl"] > p["dmax_mm"]:
                over.append(f"the tip moves {v['defl']:.4g} mm, allowed are {p['dmax_mm']:g} mm")
            if v["side"] < p["SF_side"]:
                over.append(f"it tips over sideways at {v['side']:.3g} x the load, asked is {p['SF_side']:g} x")
            if over:
                out.append(f"No section fits: even the largest, {b:g} x {h:g} mm, is not enough, because " +
                           " and ".join(over) + ". Allow a larger section, or relax the limit.")
        return out

    def notes(self, p, status, res):
        return D.cant_notes(p, res)

    def geometry(self, p, b=None, h=None, stress=False, envelope=False):
        L = p["L_mm"]
        b = p["bmax"] if b is None else b
        h = p["hmax"] if h is None else h
        hb, hh = p["bmax"], p["hmax"]
        sh = [solid("wall", box(-0.08 * L, 0, -1.2 * hb, 1.2 * hb, -1.4 * hh, 1.4 * hh), "#5d6875")]
        if stress:
            g = solid_grid(np.linspace(0, L, 41), np.linspace(-b / 2, b / 2, 5), np.linspace(-h / 2, h / 2, 9))
            P = np.asarray(g.points)
            I = b * h ** 3 / 12.0
            g.point_data["sxx"] = p["F_N"] * (L - P[:, 0]) * P[:, 2] / I      # bending: tension on top
            S = p["S_MPa"]
            sh.append(field("beam", g, "sxx", (-S, S), "Bending stress σx [MPa]", cmap="coolwarm"))
        else:
            sh.append(solid("beam", box(0, L, -b / 2, b / 2, -h / 2, h / 2), STEEL))
        if envelope:
            sh.append(solid("largest", box(0, L, -hb / 2, hb / 2, -hh / 2, hh / 2), "#1f6fd1", opacity=0.12, cap=None))
        sh.append(arrow((L, 0, h / 2 + 0.35 * L), (0, 0, -1), 0.3 * L, "#8a3fc4", "load"))
        return sh

    def views(self, p, out):
        vs = []
        for r in ok_results(out):
            if r.get("b") and r.get("h"):
                b, h, nm = r["b"], r["h"], r["name"]
                vs.append(View(f"Optimum section ({nm}): {b:.4g} x {h:.4g} mm, bending stress",
                               lambda k, b=b, h=h: self.geometry(p, b, h, stress=True, envelope=True),
                               caption="Drawn from the beam formula, not from a finite-element solver. The higher "
                                       "stress in the corner at the wall and under the load is not in the picture."))
        return vs or [View("Model", lambda k: self.geometry(p))]

    def graphs(self, p, out):
        b = np.linspace(p["bmin"], p["bmax"], 200)
        # the least height that keeps each limit at each width: every margin grows with the height, so its zero is read
        # off a fine column of heights (nan: no height in the design space does)
        col = np.geomspace(p["hmin"], p["hmax"], 2000)
        ms = D.cant_margins(p, b[:, None], col[None, :])
        lines = [(name, colour, np.array([np.interp(0.0, m, col, left=p["hmin"], right=np.nan) for m in M]))
                 for M, (name, colour) in zip(ms, (("stress limit", "#d23a3a"), ("deflection limit", "#1f6fd1"),
                                                   ("sideways buckling limit", "#8a3fc4")))]

        def plot(ax, _k):
            need = np.max([y for _n, _c, y in lines], axis=0)              # nan where one limit cannot be kept
            ax.fill_between(b, need, p["hmax"], where=np.isfinite(need), color="#2e9d48", alpha=0.12, label="feasible")
            for name, colour, y in lines:
                ax.plot(b, y, color=colour, label=name)
            for i, r in enumerate(r for r in ok_results(out) if r.get("b")):
                # (short names: the legend covered the axis in the panel; two sizes: both dots show when they agree)
                ax.plot(r["b"], r["h"], "o", ms=11 - 5 * i, clip_on=False, zorder=5,
                        label="lightest: " + self.names.get(r.get("_fn"), (r["name"],))[0])
            ax.set_xlim(p["bmin"], p["bmax"])
            ax.set_ylim(p["hmin"], p["hmax"])
            ax.set_xlabel("width b [mm]")
            ax.set_ylabel("height h [mm]")
            ax.set_title("Design space")
        return [Graph("Design space and optimum", plot,
                      lambda: [(name, (b, y), ("b [mm]", "h [mm]")) for name, _c, y in lines]),
                self.bar_graph(out, "area", "Minimum section area [mm²]")]


# ======================================================================= antennas
class AntennaSpec(SystemsSpec):
    key, short, icon, study_name = "antenna", "Antenna", "settings", "Antenna 1"
    names = {"ant_nec": ("NEC-2", "NEC-2 method of moments (thin wire): every antenna type (Windows solver pack, or "
                                  "WSL)"),
             "ant_meep": ("Meep", "Meep FDTD in cylindrical coordinates: dipole and monopole (needs WSL - no Windows "
                                  "build)"),
             "ant_openems": ("openEMS", "openEMS FDTD, Cartesian grid: on a dipole, shown for reference only"),
             "ant_mom": ("Wire MoM (own)", "Method of moments for wires written for this app (Galerkin, triangle "
                                           "currents): the Yagi-Uda's second solver, and the dipole's and monopole's "
                                           "on any PC (runs in SolverStudio itself)"),
             "ant_nec_gap": ("NEC-2, one feed gap", "A small loop fed at one gap (a real loop) - shown for reference")}

    def __init__(self):
        super().__init__({"L_m": dict(lo=0.01, hi=100, dec=4, step=0.01), "h_m": dict(lo=0.005, hi=50, dec=4, step=0.01),
                          "radius_mm": dict(lo=0.01, hi=1000, dec=3),
                          "loop_d_mm": dict(lo=0.1, hi=1e5, dec=2, step=1), "loop_wire_mm": dict(lo=0.001, hi=100, dec=3),
                          "f0_MHz": dict(lo=0.1, hi=1e5, dec=3, step=10),
                          "f_start_MHz": dict(lo=0.1, hi=1e5, dec=3), "f_end_MHz": dict(lo=0.1, hi=1e5, dec=3),
                          "kind": dict(labels=D.ANT_KIND_LABELS)})
        self.meta["kind"].label = "Antenna type"
        self.meta["design"].label = "Yagi-Uda design (published)"

        def vis(p, k):
            kind = p.get("kind", "dipole")
            return {"L_m": kind == "dipole", "h_m": kind == "monopole", "radius_mm": kind in ("dipole", "monopole"),
                    "loop_d_mm": kind == "loop", "loop_wire_mm": kind == "loop", "design": kind == "yagi"}.get(k, True)
        self.groups = [
            Group("antenna", "Antenna", "settings", ["kind", "L_m", "h_m", "radius_mm", "loop_d_mm", "loop_wire_mm",
                                                     "design"], self._ant_text, visible=vis, note=self._ant_note),
            Group("sweep", "Frequency", "graph", ["f_start_MHz", "f_end_MHz", "f0_MHz"], self._freq_text,
                  visible=lambda p, k: (k == "f0_MHz") == (p.get("kind", "dipole") == "yagi")),
        ]

    # ------------------------------------------------------------------ texts
    @staticmethod
    def _ant_text(p):
        kind = p.get("kind", "dipole")
        if kind == "monopole":
            return (f"monopole {p['h_m'] * 1000:g} mm on an infinite ground plane, wire radius {p['radius_mm']:g} mm, "
                    "fed at its base")
        if kind == "loop":
            return f"small loop Ø{p['loop_d_mm']:g} mm, wire radius {p['loop_wire_mm']:g} mm, the same current all round"
        if kind == "yagi":
            return f"Yagi-Uda, {p['design']}"
        return f"dipole {p['L_m'] * 1000:g} mm tip to tip, wire radius {p['radius_mm']:g} mm, centre-fed"

    @staticmethod
    def _freq_text(p):
        if p.get("kind", "dipole") == "yagi":
            return f"design frequency {p['f0_MHz']:g} MHz (impedance swept ±10 %)"
        return f"{p['f_start_MHz']:g} - {p['f_end_MHz']:g} MHz"

    @staticmethod
    def _ant_note(p):
        kind = p.get("kind", "dipole")
        if kind == "monopole":
            return ("The ground plane is infinite and perfectly conducting (NEC-2's perfect ground; in Meep a conducting "
                    "plane that runs into the absorbing boundary). By image theory a monopole has half the impedance "
                    "of the dipole twice its height (Nikolova, Lecture 9, Eq. 9.66) - that is how this app's own wire "
                    "method of moments solves it. Without WSL the pair is NEC-2 and the own wire method of moments; "
                    "with WSL Meep joins.")
        if kind == "loop":
            return ("The textbook small loop: the same current all round (NEC-2 with an in-phase source on every side), "
                    "checked against the exact radiation resistance (Nikolova, Lecture 12, Eq. 12.28). A real loop fed "
                    "at one gap reads higher - NEC-2's one-gap result is shown for reference. Small means a "
                    "circumference under a third of a wavelength.")
        if kind == "yagi":
            d = D.YAGI_DESIGNS[p["design"]]
            txt = ("A published design scaled to the design frequency (element lengths, spacing and wire radius in "
                   "wavelengths). NEC-2 and this app's own wire method of moments (two independent formulations) "
                   "compute the forward gain and the impedance.")
            if "measured_dBd" in d:
                txt += (f" Measured: {d['measured_dBd']:g} dB over a half-wave dipole (NBS Technical Note 688, "
                        "within 0.5 dB). The report gives no driven-element length (it used a folded dipole): "
                        "0.47 wavelength here.")
            else:
                txt += (" Published NEC-2 run of this design: 9.31 dBi, 9.03 + j28.9 ohm (University of Utah ECE 5324 "
                        "NEC lecture).")
            return txt
        return ("Checked by NEC-2 (method of moments) and this app's own wire method of moments (exact thin-wire "
                "kernel, a feed gap one wire diameter wide) - the pair that runs on any Windows PC; with WSL Meep (FDTD "
                "in cylindrical coordinates) checks it too. openEMS is shown for reference.")

    def check(self, p):
        out = []
        kind = p.get("kind", "dipole")
        if kind != "yagi" and p["f_end_MHz"] <= p["f_start_MHz"]:
            out.append("The sweep must end above where it starts.")
        if kind == "dipole" and p["radius_mm"] / 1000 >= p["L_m"] / 8:
            out.append("The wire is too thick for its length (radius must be under 1/8 of the length).")
        if kind == "monopole" and p["radius_mm"] / 1000 >= p["h_m"] / 4:
            out.append("The wire is too thick for its height (radius must be under 1/4 of the height).")
        if kind == "loop":
            lam = D.C_LIGHT / (p["f_end_MHz"] * 1e6) * 1000
            if math.pi * p["loop_d_mm"] > lam / 3:
                out.append(f"The loop is not small at {p['f_end_MHz']:g} MHz: its circumference must be under a third "
                           f"of a wavelength (under {lam / 3 / math.pi:.4g} mm across).")
            if p["loop_wire_mm"] >= math.pi * p["loop_d_mm"] / 90:
                out.append("The loop wire is too thick for the thin-wire model (radius must be under 1/90 of the "
                           "circumference).")
        return out

    # ------------------------------------------------------------------ model
    def geometry(self, p, current=None):
        kind = p.get("kind", "dipole")
        if kind == "monopole":
            return self._monopole(p, current)
        if kind == "loop":
            d, w = p["loop_d_mm"], max(p["loop_wire_mm"], p["loop_d_mm"] / 80)
            tor = pv.ParametricTorus(ringradius=d / 2, crosssectionradius=w).triangulate()
            return [solid("loop", tor, "#c8a03a")]
        if kind == "yagi":
            els, drv, a, _f0, _d = D.yagi_elements(p)
            sh = []
            gap = max(0.01 * els[drv][1] * 1000, 2.5 * a * 1000)
            for i, (x, L) in enumerate(els):
                x, L, r = x * 1000, L * 1000, max(a * 1000, L * 1000 / 150)
                col = "#c8a03a" if i == drv else STEEL
                if i == drv:
                    arm = L / 2 - gap / 2
                    for j, sgn in enumerate((1, -1)):
                        sh.append(solid(f"el{i}_{j}", cylinder((x, 0, sgn * (gap / 2 + arm / 2)), (0, 0, 1), r, arm,
                                                               res=32), col))
                    sh.append(solid("feed", box(x - 1.6 * r, x + 1.6 * r, -1.6 * r, 1.6 * r, -gap / 2, gap / 2), RED))
                else:
                    sh.append(solid(f"el{i}", cylinder((x, 0, 0), (0, 0, 1), r, L, res=32), col))
            return sh
        L, r = p["L_m"] * 1000, p["radius_mm"]
        gap = max(0.02 * L, 2.5 * r * 0.2, 1.0)
        arm = L / 2 - gap / 2
        sh = []
        for i, sgn in enumerate((1, -1)):
            c = (0, 0, sgn * (gap / 2 + arm / 2))
            m = cylinder(c, (0, 0, 1), r, arm, res=48)
            if current is None:
                sh.append(solid(f"arm{i}", m, "#c8a03a"))
            else:
                z = np.abs(np.asarray(m.points)[:, 2])
                m.point_data["I"] = current(z)
                sh.append(field(f"arm{i}", m, "I", (0, 1), "Current |I| / max (sinusoidal)", cmap="viridis",
                                cap="solid", bar=(i == 0)))
        sh.append(solid("feed", box(-1.6 * r, 1.6 * r, -1.6 * r, 1.6 * r, -gap / 2, gap / 2), RED))
        return sh

    def _monopole(self, p, current=None):
        h, r = p["h_m"] * 1000, p["radius_mm"]
        gap = max(0.02 * h, 0.5 * r, 1.0)
        m = cylinder((0, 0, gap + (h - gap) / 2), (0, 0, 1), r, h - gap, res=48)
        if current is None:
            sh = [solid("wire", m, "#c8a03a")]
        else:
            m.point_data["I"] = current(np.asarray(m.points)[:, 2])
            sh = [field("wire", m, "I", (0, 1), "Current |I| / max (sinusoidal)", cmap="viridis", cap="solid")]
        R = 1.3 * h
        sh.append(solid("ground", pv.Disc(center=(0, 0, 0), inner=0, outer=R, normal=(0, 0, 1), c_res=96).triangulate(),
                        "#8a96a3", opacity=0.55, cap=None))
        sh.append(solid("feed", box(-1.6 * r, 1.6 * r, -1.6 * r, 1.6 * r, 0, gap), RED))
        return sh

    def _f_res(self, out, p):
        fr = [r["f_res"] for r in ok_results(out) if r.get("f_res") and "_advisory" not in r]
        return (float(np.mean(fr)) if fr else 0.5 * (p["f_start_MHz"] + p["f_end_MHz"])), bool(fr)

    @staticmethod
    def _pattern_surface(th, U, R0, ph_max=2 * math.pi):
        """A 3-D pattern surface from U(theta) (axisymmetric about z), coloured in dBi."""
        P = 2 * math.pi * np.trapezoid(U * np.sin(th), th)
        Dth = 4 * math.pi * U / P
        ph = np.linspace(0, ph_max, 73)
        TT, PP = np.meshgrid(th, ph, indexing="ij")
        rr = R0 * (U / U.max())[:, None] * np.ones_like(PP)
        X, Y, Z = rr * np.sin(TT) * np.cos(PP), rr * np.sin(TT) * np.sin(PP), rr * np.cos(TT)
        grid = pv.StructuredGrid(X, Y, Z)
        dbi = 10 * np.log10(np.maximum(Dth, 1e-6))
        # the values go on the grid (in its point order), before extract_surface - review 2026-12-24: extract_surface
        # reorders the points, so values set on its output put 85 % of the colours on the wrong points
        grid.point_data["D"] = np.repeat(dbi[:, None], len(ph), axis=1).ravel(order="F")
        surf = grid.extract_surface()
        return surf, dbi

    def views(self, p, out):
        kind = p.get("kind", "dipole")
        if kind == "yagi":
            return self._yagi_views(p, out)
        if kind == "loop":
            th = np.linspace(1e-3, math.pi - 1e-3, 181)
            surf, dbi = self._pattern_surface(th, np.sin(th) ** 2, 0.8 * p["loop_d_mm"] * 6)

            def pattern(_k):
                return self.geometry(p) + [field("pattern", surf, "D", (max(float(dbi.max()) - 20, -10), float(dbi.max())),
                                                 "Directivity [dBi]", cap=None, opacity=0.85, in_bounds=False)]
            return [View("Radiation pattern of a small loop: sin² θ, directivity 1.5 (formula, not from the solvers)",
                         pattern),
                    View("Model", lambda _k: self.geometry(p))]
        f, at_res = self._f_res(out, p)
        k = 2 * math.pi * f * 1e6 / D.C_LIGHT
        half = p["L_m"] / 2 if kind == "dipole" else p["h_m"]          # arm length (the monopole: its height)
        hl = k * half
        zz = np.linspace(0.0, half, 400)
        i_peak = max(float(np.abs(np.sin(k * (half - zz))).max()), 1e-12)

        def current(z_mm):
            return np.abs(np.sin(k * np.clip(half - np.abs(z_mm) / 1000.0, 0.0, None))) / i_peak

        if kind == "monopole":
            th = np.linspace(1e-3, math.pi / 2, 91)                    # the upper half space only
        else:
            th = np.linspace(1e-3, math.pi - 1e-3, 181)
        F = (np.cos(hl * np.cos(th)) - math.cos(hl)) / np.sin(th)
        # the monopole radiates into half the space: twice the dipole's directivity - _pattern_surface integrates over
        # the theta given (the upper half only), which already doubles it (review 2026-12-24: 3 dB were added on top,
        # 8.17 dBi for a quarter wave instead of 5.16)
        surf, dbi = self._pattern_surface(th, F ** 2, 1.6 * half * 1000)
        name = "at resonance" if at_res else "at mid-sweep (no resonance found)"

        def pattern(_k):
            return self.geometry(p) + [field("pattern", surf, "D", (max(float(dbi.max()) - 20, -10), float(dbi.max())),
                                             "Directivity [dBi]", cap=None, opacity=0.85, in_bounds=False)]
        return [View(f"Radiation pattern {name}, {f:.4g} MHz (sinusoidal-current formula, not from the solvers)",
                     pattern),
                View(f"Current along the wire {name} (sinusoidal-current formula)",
                     lambda _k: self.geometry(p, current=current)),
                View("Model", lambda _k: self.geometry(p))]

    def _yagi_views(self, p, out):
        els, _drv, _a, f0, _d = D.yagi_elements(p)
        span = max(abs(els[-1][0] - els[0][0]), max(L for _, L in els)) * 1000
        rr = [r for r in ok_results(out) if "_pattern" in r]

        def pattern(_k):
            sh = self.geometry(p)
            cx = 0.5 * (els[0][0] + els[-1][0]) * 1000
            for i, r in enumerate(rr):
                phi, g = r["_pattern"]
                gmax = float(np.max(g))
                rad = 1.2 * span * np.clip((g - gmax + 30.0) / 30.0, 0.0, None)      # 30 dB below the peak = centre
                ph = np.radians(phi)
                pts = np.c_[cx + rad * np.cos(ph), rad * np.sin(ph), np.zeros_like(ph)]
                sh.append(line_shape(f"pat{i}", pts, color=["#1f6fd1", "#e07b16", "#2e9d48"][i % 3], width=3.0))
            return sh
        names = ", ".join(f"{r['name']} ({c})" for r, c in zip(rr, ("blue", "orange", "green")))
        return [View(f"Gain in the horizontal plane at {f0 / 1e6:g} MHz, from the solvers: {names or 'no result'} "
                     "(radius: 0 to 30 dB above the centre)", pattern,
                     caption="Each curve is the computed gain around the antenna in the plane of the boom; the centre "
                             "is 30 dB below the peak."),
                View("Model", lambda _k: self.geometry(p))]

    def graphs(self, p, out):
        kind = p.get("kind", "dipole")
        rr = [r for r in out.get("res", []) if "_curves" in r and "error" not in r]
        if kind == "yagi":
            pr = [r for r in ok_results(out) if "_pattern" in r]

            def gplot(ax, _k):
                for r in pr:
                    phi, g = r["_pattern"]
                    ax.plot(phi, g, label=r["name"])
                ax.set_xlabel("direction in the horizontal plane φ [deg] (0 = forward)")
                ax.set_ylabel("gain [dBi]")
                ax.set_xlim(0, 360)

            def zplot(ax, _k):
                for r in rr:
                    c = r["_curves"]
                    ls = "-" if r.get("_fn") == "ant_nec" else "--"
                    ax.plot(c["f_MHz"], c["R"], ls, label=f"R {r['name']}")
                    if c.get("X") is not None:
                        ax.plot(c["f_MHz"], c["X"], ls, label=f"X {r['name']}", alpha=0.7)
                ax.axhline(0, color="black", lw=0.7)
                ax.set_xlabel("frequency [MHz]")
                ax.set_ylabel("input impedance [ohm]")
            return [Graph("Gain around the antenna (horizontal plane)", gplot,
                          lambda: [(r["name"], (r["_pattern"][0], r["_pattern"][1]), ("phi [deg]", "gain [dBi]"))
                                   for r in pr]),
                    Graph("Input impedance R + jX vs frequency", zplot,
                          lambda: sum(([(f"R {r['name']}", (r["_curves"]["f_MHz"], r["_curves"]["R"]), ("f [MHz]", "R [ohm]"))]
                                       + ([(f"X {r['name']}", (r["_curves"]["f_MHz"], r["_curves"]["X"]), ("f [MHz]", "X [ohm]"))]
                                          if r["_curves"].get("X") is not None else []) for r in rr), [])),
                    self.bar_graph(out, "G_fwd", "Forward gain [dBi]")]

        def plot(ax, _k):
            for r in rr:
                c = r["_curves"]
                ls = ":" if "_advisory" in r else "-"
                ax.plot(c["f_MHz"], c["R"], ls, label=f"R {r['name']}")
                if c.get("X") is not None and kind != "loop":
                    ax.plot(c["f_MHz"], c["X"], ls, label=f"X {r['name']}", alpha=0.7)
            if kind == "loop":
                ff = np.linspace(p["f_start_MHz"], p["f_end_MHz"], 41)
                ax.plot(ff, [D.loop_rrad_exact(f * 1e6, p["loop_d_mm"] / 2000) for f in ff], "k--",
                        label="exact, same current all round")
                ax.set_yscale("log")
                ax.set_ylabel("radiation resistance [ohm]")
            else:
                ax.axhline(0, color="black", lw=0.7)
                ax.set_ylabel("input impedance [ohm]")
            ax.set_xlabel("frequency [MHz]")

        def series():
            s = []
            for r in rr:
                c = r["_curves"]
                s.append((f"R {r['name']}", (c["f_MHz"], c["R"]), ("f [MHz]", "R [ohm]")))
                if c.get("X") is not None:
                    s.append((f"X {r['name']}", (c["f_MHz"], c["X"]), ("f [MHz]", "X [ohm]")))
            return s
        g = [Graph("Radiation resistance vs frequency" if kind == "loop" else "Input impedance R + jX vs frequency",
                   plot, series)]
        g.append(self.bar_graph(out, "Rrad_mid", "Radiation resistance at mid-sweep [ohm]") if kind == "loop" else
                 self.bar_graph(out, "f_res", "First resonance [MHz]"))
        return g


# ======================================================================= radiation shielding
RAD_COLOURS = {"iron": "#7c8794", "lead": "#4f5660", "aluminium": "#c3cad2", "water": WATER, "polyethylene": "#e6e0cc"}
M_NEUTRON_MEV = 939.56542                # neutron rest energy (MeV), for the neutron's speed in the track view


class RadiationSpec(SystemsSpec):
    """A gamma-ray or neutron pencil beam through a slab of one to three layers, or a 1 MeV gamma-ray point source
    inside a medium (modules/systems/domains.py: rad_*). Two codes run the same problem: Geant4 and, for gamma rays,
    SolverStudio's own Monte Carlo (Windows solver pack) or OpenMC (WSL); for neutrons OpenMC (WSL only)."""
    key, short, icon, study_name = "radiation", "Radiation shielding", "warning", "Shield 1"
    names = {"rad_openmc": ("OpenMC", "OpenMC 0.15 Monte Carlo, ENDF/B-VIII.0 photon and neutron data - Linux only: "
                                      "runs under WSL (gamma rays: replaced by SolverStudio MC when the Windows solver "
                                      "pack is installed)"),
             "rad_own": ("SolverStudio MC", "SolverStudio's own photon Monte Carlo, ENDF/B-VIII.0 photon data - runs "
                                            "on Windows without WSL (gamma rays only)"),
             "rad_geant4": ("Geant4", "Geant4 Monte Carlo: Livermore electromagnetic physics for gamma rays, "
                                      "high-precision (HP) neutron models on G4NDL 4.7.1 (JEFF-3.3) for neutrons")}
    HALF = 1000.0                # the slab's half-width in the solvers: 100 cm

    def __init__(self):
        super().__init__({"energy_MeV": dict(lo=0.015, hi=20, dec=4, step=0.1),
                          "thickness_cm": dict(lo=0.001, hi=500, dec=3),
                          "particles": dict(lo=1000, hi=1e9, integer=True),
                          "n_particles": dict(lo=1000, hi=1e9, integer=True),
                          "n_energy_MeV": dict(lo=0.1, hi=20, dec=4, step=0.1),
                          "thickness2_cm": dict(lo=0.001, hi=500, dec=3),
                          "thickness3_cm": dict(lo=0.001, hi=500, dec=3),
                          "r_mfp": dict(lo=0.5, hi=10, dec=1, step=0.5)})
        M = self.meta
        for k in ("material", "material2", "material3"):
            M[k].labels = dict(D.RAD_LABELS)
        M["material"].label = "Material"
        M["material2"].label, M["material3"].label = "Layer 2 material", "Layer 3 material"
        M["ptype"].label = "Particle"
        M["ptype"].labels = {"gamma": "Gamma rays (photons)", "neutron": "Neutrons"}
        M["source"].label = "Source"
        M["source"].labels = {"beam": "Beam onto a slab", "point": "Point source inside a medium"}
        M["n_layers"].label = "Layers"
        M["n_layers"].labels = {1: "1 (one material)", 2: "2", 3: "3"}
        M["r_mfp"].tip = ("How far from the source the flux and the buildup factor are reported, in mean free paths of "
                          "1 MeV photons in the medium (1 mfp = 14.2 cm of water, 2.14 cm of iron, 1.30 cm of lead)")
        self.groups = [
            Group("source", "Source", "load",
                  ["ptype", "source", "energy_MeV", "n_energy_MeV", "particles", "n_particles"],
                  self._source_text, visible=self._source_visible,
                  note="Beam: a narrow beam of particles of one energy hits the slab head-on. Point source: 1 MeV "
                       "gamma rays sent out evenly in every direction from a point inside a large block of the "
                       "medium. Neutrons: 0.1 - 20 MeV (D-T fusion neutrons are 14.1 MeV), followed down to 1 eV; "
                       "Geant4 needs about 3 ms per neutron, so neutrons have their own, smaller default count."),
            Group("shield", "Shield", "material",
                  ["n_layers", "material", "thickness_cm", "material2", "thickness2_cm", "material3", "thickness3_cm",
                   "r_mfp"], self._shield_text, visible=self._shield_visible, label_for=self._shield_label,
                  note="Beam: layer 1 faces the beam; the slab is 2 x 2 m. Neutron shields: water, polyethylene, iron "
                       "or lead. Point source: water, iron or lead (the media with published 1 MeV buildup factors); "
                       "the distance is in mean free paths of 1 MeV photons, and the medium reaches 5 mean free paths "
                       "beyond the farthest point reported."),
        ]

    # ------------------------------------------------------------------ values
    @staticmethod
    def _neutron(p):
        return D.rad_kind(p) == "neutron"

    def _word(self, p):
        return "neutron" if self._neutron(p) else "photon"

    @staticmethod
    def _mu_point(p):
        """1 MeV mu without coherent scattering of the medium (1/cm): the ENDF/B-VIII.0 value once it has been read
        for a run, else NUREG/CR-5740's (they differ by at most 0.7 %) - drawing and labels only."""
        m = p["material"]
        xs = D.rad_xs_cached("photon", D.RAD_POINT_MEV, [m])
        if xs and m in xs:
            return xs[m]["endf_nc"]
        return D.NUREG_MU_NC_1MEV.get(m, 0.07) * D.RAD_MATERIALS[m][1]

    def _source_text(self, p):
        n = D.rad_histories(p)
        if D.rad_is_point(p):
            return f"1 MeV gamma-ray point source (isotropic), {n:,} photons"
        if self._neutron(p):
            return f"{p['n_energy_MeV']:g} MeV neutron pencil beam, {n:,} neutrons"
        return f"{p['energy_MeV']:g} MeV photon pencil beam, {n:,} photons"

    def _source_visible(self, p, k):
        if k == "energy_MeV":
            return not self._neutron(p) and not D.rad_is_point(p)
        if k == "n_energy_MeV":
            return self._neutron(p)
        if k == "particles":
            return not self._neutron(p)
        if k == "n_particles":
            return self._neutron(p)
        return True

    def _shield_text(self, p):
        if D.rad_is_point(p):
            mu = self._mu_point(p)
            return (f"{D.RAD_LABELS[p['material']].lower()} all around the source; flux reported at "
                    f"{p['r_mfp']:g} mean free paths ({p['r_mfp'] / mu:.3g} cm)")
        lay = D.rad_layers(p)
        if len(lay) == 1:
            return f"{p['material']} slab, {p['thickness_cm']:g} cm thick (2 x 2 m)"
        return " + ".join(f"{t:g} cm {m}" for m, t in lay) + " (2 x 2 m)"

    def _shield_visible(self, p, k):
        if D.rad_is_point(p):
            return k in ("material", "r_mfp")
        n = int(p.get("n_layers", 1))
        return {"r_mfp": False, "material2": n >= 2, "thickness2_cm": n >= 2, "material3": n >= 3,
                "thickness3_cm": n >= 3}.get(k, True)

    def _shield_label(self, p, k):
        n = int(p.get("n_layers", 1))
        if k == "material":
            if D.rad_is_point(p):
                return "Medium (all around the source)"
            return "Material" if n == 1 else "Layer 1 material (beam side)"
        if k == "thickness_cm":
            return "Slab thickness" if n == 1 else "Layer 1 thickness"
        return None

    def check(self, p):
        out = []
        if D.rad_is_point(p):
            if self._neutron(p):
                out.append("The point source sends out 1 MeV gamma rays (the energy of the published buildup "
                           "factors) - choose gamma rays, or a beam onto a slab for neutrons.")
            if p["material"] not in D.RAD_POINT_MATERIALS:
                out.append("Around the point source: water, iron or lead (the media with published 1 MeV buildup "
                           "factors).")
            if abs(p["r_mfp"] * 10 - round(p["r_mfp"] * 10)) > 1e-6:
                out.append("The distance goes in steps of 0.1 mean free path.")
            return out
        lay = D.rad_layers(p)
        if self._neutron(p):
            bad = sorted({D.RAD_LABELS[m].lower() for m, _ in lay if m not in D.RAD_NEUTRON_MATERIALS})
            if bad:
                out.append(f"Neutron shields: water, polyethylene, iron or lead (not {', '.join(bad)}).")
        if sum(t for _m, t in lay) > 500.0:
            out.append("The slab may be at most 500 cm thick in all.")
        return out

    def solve(self, p, workdir, disabled, progress):
        out = super().solve(p, workdir, disabled, progress)
        out["notes"] = self._notes(p)
        return out

    @staticmethod
    def _pair_note(p):
        """Which two codes this PC runs for the study, in plain words (gamma rays without WSL: SolverStudio MC + Geant4;
        neutrons need OpenMC, which is Linux only)."""
        if D.rad_kind(p) == "photon":
            if D.rad_own_available():
                return ("Codes: SolverStudio's own photon Monte Carlo (ENDF/B-VIII.0 photon data) and Geant4 (Livermore) "
                        "- the pair that runs on Windows without WSL.")
            return "Codes: OpenMC (ENDF/B-VIII.0, under WSL) and Geant4 (Livermore)."
        return D.rad_without_wsl_note(p) or "Codes: OpenMC (ENDF/B-VIII.0, under WSL) and Geant4 (HP neutrons, G4NDL)."

    def _notes(self, p):
        """What the banner says under the verdict: which codes ran, the data each code used, where they differ, what
        'uncollided' means for this source."""
        notes = [self._pair_note(p)]
        if D.rad_is_point(p):
            m = p["material"]
            xs = D.rad_xs_cached("photon", D.RAD_POINT_MEV, [m])
            if xs:
                mu = xs[m]["endf_nc"]
                nu = D.NUREG_MU_NC_1MEV[m] * D.RAD_MATERIALS[m][1]
                notes.append(f"Uncollided = photons still at 1 MeV (coherent scattering is not counted as a collision, "
                             f"as for the published buildup factors). Exact: mu without coherent scattering "
                             f"{mu:.5g} /cm (ENDF/B-VIII.0; NUREG/CR-5740: {nu:.5g} /cm). Exposure buildup: weighted "
                             f"by E x mu_en/rho of air (NIST).")
            b = D.NUREG_B_1MEV.get(m, {}).get(round(float(p["r_mfp"]), 6))
            if b is not None:
                notes.append(f"Published exposure buildup at {p['r_mfp']:g} mfp (NUREG/CR-5740): {b:g}.")
            return notes
        if self._neutron(p):
            lay = D.rad_layers(p)
            E = D.rad_energy(p)
            xs = D.rad_xs_cached("neutron", E, [m for m, _ in lay])
            if xs:
                parts = [f"{m} {xs[m]['endf']:.5g} vs {xs[m]['g4ndl']:.5g} /cm "
                         f"({100 * (xs[m]['g4ndl'] / xs[m]['endf'] - 1):+.2f} %)"
                         for m in dict.fromkeys(m for m, _ in lay) if "g4ndl" in xs[m]]
                shift = D.rad_library_shift(p)
                txt = (f"Neutron data: ENDF/B-VIII.0 (OpenMC's library; the exact answer), Geant4 G4NDL 4.7.1 "
                       f"(JEFF-3.3). Total cross sections at {E:g} MeV: " + "; ".join(parts) + ".")
                if shift is not None:
                    other = "OpenMC's" if D.rad_openmc_available() else "the ENDF/B-VIII.0 exact answer"
                    txt += (f" So Geant4's uncollided transmission is expected {100 * (shift - 1):+.2f} % from "
                            f"{other}; the tolerance allows it.")
                notes.append(txt)
                if abs(E - 14.0) <= 0.15:
                    jd = [f"{m} {D.JENDL5_SIGMA_T_14MEV[m]:.5g} /cm" for m in dict.fromkeys(m for m, _ in lay)
                          if m in D.JENDL5_SIGMA_T_14MEV]
                    notes.append("JENDL-5 at 14 MeV (an independent evaluation, information): " + "; ".join(jd) + ".")
        return notes

    # ------------------------------------------------------------------ attenuation (exact, uncollided beam)
    def _atten(self, p, out=None):
        """Attenuation coefficient of each layer (1/cm) and where it comes from: gamma rays - the NIST table; neutrons
        - Sigma_t of ENDF/B-VIII.0 (OpenMC's data, read for the run); one layer otherwise - from the solvers'
        uncollided transmission. (None, '') when not known."""
        lay = D.rad_layers(p)
        E = D.rad_energy(p)
        if self._neutron(p):
            xs = D.rad_xs_cached("neutron", E, [m for m, _ in lay])
            if xs and all(m in xs for m, _ in lay):
                return [xs[m]["endf"] for m, _ in lay], "ENDF/B-VIII.0, OpenMC's data"
        else:
            mus = [D.NIST_MU.get(m, {}).get(round(float(E), 6)) for m, _ in lay]
            if all(mu is not None for mu in mus):
                return [mu * D.RAD_MATERIALS[m][1] for mu, (m, _t) in zip(mus, lay)], "NIST XCOM"
        if len(lay) == 1:
            un = [r["uncollided"] for r in ok_results(out or {}) if r.get("uncollided")]
            if un:
                mu = -math.log(max(float(np.mean(un)), 1e-300)) / lay[0][1]
                # every particle crossed without interacting (a thin slab, few histories): no attenuation can be read
                # from that - unknown, not 0 (review 2026-12-24: mu = -0.0 divided the half-value layer by zero and
                # the results never opened)
                if mu > 0:
                    return [mu], "the solvers"
        return None, ""

    def _mu(self, p, out=None):
        """One layer: its linear attenuation coefficient (1/mm) and where it comes from; (None, '') otherwise."""
        mus, src = self._atten(p, out)
        if mus is None or len(mus) != 1:
            return None, ""
        return mus[0] / 10.0, src

    def _layer_x(self, p):
        """Faces of the layers along the beam (cm): 0, ..., the slab's back face."""
        return np.r_[0.0, np.cumsum([t for _m, t in D.rad_layers(p)])]

    def _tau(self, p, mus, s):
        """Optical depth (mean free paths) of the unscattered beam at depth s (cm), layer by layer."""
        xs = self._layer_x(p)
        s = np.asarray(s, float)
        tau = np.zeros_like(s)
        for i, mu in enumerate(mus):
            tau += mu * np.clip(s - xs[i], 0.0, xs[i + 1] - xs[i])
        return tau

    MAX_TICKS = 10

    def _halvings_mm(self, p, mus):
        """[(k, depth mm)] where the unscattered beam is down to 1/2^k inside the slab - at most MAX_TICKS of them,
        spread over the slab (found 2026-12-13: 500 cm of lead drew 1321 ticks with 398-digit labels)."""
        xs = self._layer_x(p)
        if len(mus) == 1:                                   # one layer: every half-value layer, ln 2 / mu
            hvl = math.log(2.0) / mus[0] * 10.0
            n = int(xs[-1] * 10.0 / hvl)
            depth = lambda k: k * hvl                       # noqa: E731
        else:
            s = np.linspace(0.0, xs[-1], 20001)
            tau = self._tau(p, mus, s)
            n = int(tau[-1] / math.log(2.0))
            depth = lambda k: float(np.interp(k * math.log(2.0), tau, s)) * 10.0      # noqa: E731
        ks = range(1, n + 1) if n <= self.MAX_TICKS else sorted({int(round(x)) for x in np.linspace(1, n, self.MAX_TICKS)})
        return [(k, depth(k)) for k in ks]

    @staticmethod
    def _halving_label(k):
        return f"1/{2 ** k}" if k <= 12 else f"2^-{k}"

    # ------------------------------------------------------------------ drawing
    C_CM_NS = 29.9792458                 # speed of light, cm per ns
    FRAMES = 60

    def camera(self):
        return (0.0, -1.0, 0.0), (0.0, 0.0, 1.0)            # side view: the beam runs to the right, the map faces us

    def geometry(self, p, beam=None):
        if D.rad_is_point(p):
            return self._point_geometry(p)
        xs = self._layer_x(p) * 10.0
        t = xs[-1]
        H = self.HALF
        sh = []
        for i, (m, _t) in enumerate(D.rad_layers(p)):
            sh.append(solid("slab" if i == 0 else f"slab{i + 1}", box(xs[i], xs[i + 1], -H, H, -H, H),
                            RAD_COLOURS.get(m, "#7c8794"), opacity=0.55 if beam is not None else 1.0))
        sh.append(solid("source", sphere((-300, 0, 0), 12), RED, in_bounds=False))
        sh.append(solid("detector", box(t + 1, t + 3, -H, H, -H, H), GREEN, opacity=0.25, cap=None, in_bounds=False))
        if beam is None:
            sh.append(arrow((-288, 0, 0), (1, 0, 0), 270, RED, "beam"))
        else:
            sh.append(beam)
        return sh

    @staticmethod
    def _ring(name, r, color=GREEN, width=3.0, y=-1.0):
        a = np.linspace(0.0, 2.0 * math.pi, 181)
        return line_shape(name, np.c_[r * np.cos(a), np.full(len(a), y), r * np.sin(a)], color=color, width=width)

    def _point_geometry(self, p):
        mu = self._mu_point(p)
        r = float(p["r_mfp"]) / mu * 10.0                   # mm
        R = (float(p["r_mfp"]) + 1.0) / mu * 10.0           # the shells reported (the solvers' medium is 5 mfp bigger)
        return [solid("medium", sphere((0, 0, 0), R), RAD_COLOURS.get(p["material"], WATER), opacity=0.35),
                solid("source", sphere((0, 0, 0), max(0.03 * R, 2.0)), RED, in_bounds=False),
                self._ring("distance", r)]

    @staticmethod
    def _computed(out):
        """The results that carry a fluence map and tracks, first solver first."""
        return [r for r in ok_results(out) if r.get("_map")]

    @staticmethod
    def _agreement(a, b):
        """Cell-by-cell agreement of two codes' fluence maps: (median |difference| / combined sigma over the cells
        both computed to better than 10 %, that cell count) - pure statistical noise gives 0.67."""
        ma, sa = np.asarray(a["_map"]["mean"], float), np.asarray(a["_map"]["sd"], float)
        mb, sb = np.asarray(b["_map"]["mean"], float), np.asarray(b["_map"]["sd"], float)
        if ma.shape != mb.shape:
            return None
        ok = (ma > 0) & (mb > 0) & (sa < 0.1 * ma) & (sb < 0.1 * mb)
        if ok.sum() < 10:
            return None
        z = np.abs(ma - mb) / np.sqrt(sa ** 2 + sb ** 2)
        return float(np.median(z[ok])), int(ok.sum())

    def _region(self, r):
        """The map's plane in mm: x edges, z edges."""
        return np.asarray(r["_map"]["x"], float) * 10.0, np.asarray(r["_map"]["z"], float) * 10.0

    def _slab_box(self, p, r, opacity=0.16):
        x, z = self._region(r)
        xs = self._layer_x(p) * 10.0
        R = float(z[-1])
        return [solid("slab" if i == 0 else f"slab{i + 1}", box(xs[i], xs[i + 1], -R, R, -R, R),
                      RAD_COLOURS.get(m, "#7c8794"), opacity=opacity, cap=None)
                for i, (m, _t) in enumerate(D.rad_layers(p))]

    def _slab_outline(self, p, r, color="#e8eef5"):
        x, z = self._region(r)
        xs = self._layer_x(p) * 10.0
        t, R = xs[-1], float(z[-1])
        sh = [line_shape("slab_edge", [(0, -0.5, -R), (t, -0.5, -R), (t, -0.5, R), (0, -0.5, R), (0, -0.5, -R)],
                         color=color, width=2.5, in_bounds=True)]
        for i, xi in enumerate(xs[1:-1]):                  # the faces between layers
            sh.append(line_shape(f"layer_edge{i + 1}", [(xi, -0.5, -R), (xi, -0.5, R)], color=color, width=1.5,
                                 in_bounds=True))
        return sh

    def _labels(self, p, r, ticks=None):
        x, z = self._region(r)
        xs = self._layer_x(p) * 10.0
        t, R = xs[-1], float(z[-1])
        w = self._word(p)
        lay = D.rad_layers(p)
        tot, unc = float(r.get("total") or 0), float(r.get("uncollided") or 0)
        through = f"{w}s that got through"
        if tot > 0:                                         # the solver's own counts
            through = f"1 in {1 / tot:.3g} {w}s gets through" + (f" (1 in {1 / unc:.3g} without scattering)"
                                                                 if unc > 0 else "")
        name = (f"{D.RAD_LABELS.get(lay[0][0], lay[0][0])} slab, {lay[0][1]:g} cm" if len(lay) == 1 else
                " | ".join(f"{D.RAD_LABELS.get(m, m)} {tt:g} cm" for m, tt in lay))
        beam = f"{D.rad_energy(p):g} MeV beam" if not self._neutron(p) else f"{D.rad_energy(p):g} MeV neutron beam"
        pts = [(t / 2, 0.0, 0.9 * R), (float(x[0]) + 4.0, 0.0, 0.0), (t + 0.5 * (float(x[-1]) - t), 0.0, -0.6 * R)]
        txt = [name, beam, through]
        for k, xk in ticks or []:
            pts.append((xk, 0.0, -0.22 * R))
            txt.append(self._halving_label(k))
        return pts, txt

    def _tracks(self, r):
        """The solver's histories in mm, keV and ns: [(points (n, 3), energy per point, time per point)]."""
        out = []
        for tr in r.get("_tracks") or []:
            P = np.asarray(tr["p"], float) * 10.0
            if len(P) < 2:
                continue
            E = np.asarray(tr["E"], float) / 1e3
            if "t" in tr and len(tr["t"]) == len(P):
                T = np.asarray(tr["t"], float)
            else:                                            # no time recorded: from the path length at light speed
                T = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))] / (10.0 * self.C_CM_NS)
            out.append((P, E, T))
        return out

    def _track_shapes(self, p, r, tracks, t_now):
        """The tracks up to time t_now (ns): each straight piece coloured by the energy the particle had on it, and a
        dot where each particle still in flight is now."""
        E0 = float(D.rad_energy(p)) * 1e3
        a, b, e, heads, he = [], [], [], [], []
        for P, E, T in tracks:
            if T[0] > t_now:
                continue
            for j in range(len(P) - 1):
                if T[j] >= t_now:
                    break
                if T[j + 1] <= t_now:
                    q = P[j + 1]
                else:                                        # in flight on this piece: cut it where it is now
                    f = (t_now - T[j]) / max(T[j + 1] - T[j], 1e-30)
                    q = P[j] + f * (P[j + 1] - P[j])
                    heads.append(q)
                    he.append(E[j])
                a.append(P[j])
                b.append(q)
                e.append(E[j])
        sh = self._slab_box(p, r)
        neutron = self._neutron(p)
        lo = D.RAD_N_CUT_EV / 1e3 if neutron else D.RAD_G_CUT_EV / 1e3          # keV
        clim = (lo, max(E0, lo * 1.001))
        title = "Neutron energy [keV]" if neutron else "Photon energy [keV]"
        if a:
            n = len(a)
            pts = np.empty((2 * n, 3))
            pts[0::2], pts[1::2] = a, b
            lines = np.c_[np.full(n, 2), np.arange(0, 2 * n, 2), np.arange(1, 2 * n, 2)].ravel()
            m = pv.PolyData(pts, lines=lines)
            m.cell_data["E"] = np.clip(np.asarray(e, float), clim[0], clim[1])
            sh.append(field("tracks", m, "E", clim, title, cap=None, log=True, in_bounds=False, line_width=2.0))
        if heads:
            hm = pv.PolyData(np.asarray(heads, float))
            hm.point_data["E"] = np.clip(np.asarray(he, float), clim[0], clim[1])
            sh.append(field("neutrons" if neutron else "photons", hm, "E", clim, title, cap=None, bar=False, log=True,
                            in_bounds=False, render_points_as_spheres=True, point_size=11))
        return sh

    def _map_shapes(self, p, r, ticks=None):
        x, z = self._region(r)
        phi = np.asarray(r["_map"]["mean"], float)
        pos = phi[phi > 0]
        hi = float(pos.max()) if len(pos) else 1.0
        lo = max(float(np.percentile(pos, 2)) if len(pos) else 1e-6, hi * 1e-6)
        g = pv.RectilinearGrid(x, np.array([0.0]), z)
        g.cell_data["phi"] = np.clip(phi.ravel(), lo, hi)                  # x fastest, then z: the map's own order
        W = "Neutron" if self._neutron(p) else "Photon"
        sh = [field("fluence", g, "phi", (lo, hi), f"{W} fluence\nper source {self._word(p)} [1/cm²]", cmap="inferno",
                    cap=None, log=True)] + self._slab_outline(p, r)
        R = float(z[-1])
        for k, xk in ticks or []:                          # halving ruler: a tick where each half is gone
            sh.append(line_shape(f"hvl_{k}", [(xk, -0.6, -0.15 * R), (xk, -0.6, 0.15 * R)], color="#9fe7ff",
                                 width=2.0, in_bounds=False))
        return sh

    def _time_frames(self, p, tracks):
        """Frame k -> time (ns). Photons: evenly in time up to when most histories have ended. Neutrons slow down from
        centimetres per nanosecond to a few per microsecond: evenly in log time."""
        ends = np.array([T[-1] for _P, _E, T in tracks])
        t_end = float(np.percentile(ends, 95)) if len(ends) else 1.0
        if not self._neutron(p):
            return lambda k: t_end * k / (self.FRAMES - 1)
        E = D.rad_energy(p)
        v = self.C_CM_NS * math.sqrt(1.0 - (M_NEUTRON_MEV / (M_NEUTRON_MEV + E)) ** 2)     # cm / ns at E0
        t0 = 0.5 / v                                         # half-way from the source to the slab
        t_end = max(t_end, 2.0 * t0)
        return lambda k: t0 * (t_end / t0) ** (k / (self.FRAMES - 1))

    def views(self, p, out):
        if D.rad_is_point(p):
            return self._point_views(p, out)
        mus, src = self._atten(p, out)
        neutron = self._neutron(p)
        w, W = self._word(p), ("Neutron" if neutron else "Photon")
        vs = []
        rs = self._computed(out)
        ticks = self._halvings_mm(p, mus) if mus else []
        if rs:
            r = rs[0]
            nm = r["name"].split(" (")[0]
            N = D.rad_histories(p)
            tracks = self._tracks(r)
            if tracks:
                tk = self._time_frames(p, tracks)
                n_src = int(r.get("_tracks_n") or 0)
                if neutron:
                    v = self.C_CM_NS * math.sqrt(1.0 - (M_NEUTRON_MEV / (M_NEUTRON_MEV + D.rad_energy(p))) ** 2)
                    ftxt = (lambda k: f"t = {tk(k):.3g} ns after the neutrons left the source ({D.rad_energy(p):g} MeV "
                                      f"neutrons cover {v:.3g} cm per ns, slowed-down ones far less; the time runs on a "
                                      "log scale). Press play to run it slowly.")
                    what = ("Straight between collisions; every kink is a collision with a nucleus (elastic or "
                            "inelastic scattering). Neutrons below 1 eV are no longer followed. Not drawn: the gamma "
                            "rays and charged particles the neutrons make (not followed in this study).")
                else:
                    ftxt = (lambda k: f"t = {tk(k):.3f} ns after the photons left the source (light covers 30 cm "
                                      "per ns). Press play to run it slowly.")
                    what = ("Straight between interactions; every kink is a scattering. Not drawn: the electrons the "
                            "photons set free (their energy is left where they start).")
                vs.append(View(
                    f"{W} tracks - actual ({nm}, slow motion)",
                    lambda k: self._track_shapes(p, r, tracks, tk(k)), frames=self.FRAMES,
                    frame_text=ftxt, labels=lambda _k: self._labels(p, r), fit=True,
                    caption=(f"Computed by {nm}: the histories of {n_src} source {w}s from its {N:,}-{w} run (with "
                             f"any {w}s they gave off), all started together, each coloured by its energy. "
                             f"{what} The slab is 2 x 2 m - the view shows its middle.")))
            agree = self._agreement(r, rs[1]) if len(rs) > 1 else None
            if agree:
                chk = (f"{rs[1]['name'].split(' (')[0]} computed the same map: median difference {agree[0]:.2f} σ over "
                       f"{agree[1]} cells (random noise alone gives 0.67 σ).")
            elif len(rs) > 1:
                # two maps that could not be compared are not "a single solver" (review 2026-12-24)
                same = np.shape(r["_map"]["mean"]) == np.shape(rs[1]["_map"]["mean"])
                chk = (f"{rs[1]['name'].split(' (')[0]} computed a map too, but the two could not be compared cell by "
                       "cell: " + (f"fewer than 10 cells are known to better than 10 % in both (run more {w}s)."
                                   if same else "their grids differ.") + " This map is not cross-checked.")
            else:
                chk = "Single solver: not cross-checked."
            if ticks and ticks[-1][0] > len(ticks):
                ruler = (f" Blue ticks: where the {w}s that have not interacted are down to the fraction written "
                         f"(the half-value layer is {math.log(2) / mus[0]:.3g} cm, from {src})." if len(mus) == 1 else
                         f" Blue ticks: where the {w}s that have not interacted are down to the fraction written "
                         f"(attenuation from {src}).")
            elif mus and len(mus) == 1:
                ruler = (f" Blue ticks: every {math.log(2) / mus[0]:.3g} cm (the half-value layer, from {src}) halves "
                         f"the {w}s that have not interacted yet (1/2, 1/4, ...).")
            else:
                ruler = (f" Blue ticks: each halves the {w}s that have not interacted yet (1/2, 1/4, ...; attenuation "
                         f"from {src})." if ticks else "")
            vs.append(View(f"{W} fluence map - computed ({nm})", lambda _k: self._map_shapes(p, r, ticks),
                           labels=lambda _k: self._labels(p, r, ticks), fit=True,
                           caption=(f"Computed by {nm} ({N:,} {w}s): how much {w} track passes through each cell of a "
                                    f"thin plane through the beam, per source {w} (log colour scale). {chk}{ruler} "
                                    + ("Not drawn: gamma rays and charged particles made by the neutrons."
                                       if neutron else "Not drawn: electrons."))))
        if mus is not None:
            T = float(self._layer_x(p)[-1])
            t = T * 10.0
            x = np.r_[np.linspace(-300, 0, 30), np.linspace(0, t, 160), np.linspace(t, t + 300, 30)]
            I = np.where(x < 0, 1.0, np.exp(-self._tau(p, mus, np.clip(x, 0.0, t) / 10.0)))
            tube = pv.Spline(np.c_[x, np.zeros_like(x), np.zeros_like(x)], len(x)).tube(radius=10, n_sides=24)
            tube.point_data["I"] = np.interp(np.asarray(tube.points)[:, 0], x, I)
            lo = max(float(I.min()), 1e-12)
            beam = field("beam", tube, "I", (lo, 1.0), "Uncollided I / I0", cap=None, log=True, in_bounds=False)
            vs.append(View(f"Uncollided beam through the slab (attenuation from {src})", lambda _k: self.geometry(p, beam),
                           caption=f"Exact: the {w}s that never interact fall off as exp(-Σ μx) layer by layer, μ "
                                   f"from {src}. Scattered {w}s are not in this picture - see the fluence map."))
        vs.append(View("Model", lambda _k: self.geometry(p)))
        return vs

    def _point_views(self, p, out):
        vs = []
        rs = [r for r in ok_results(out) if r.get("_profile")]
        if rs:
            r = rs[0]
            nm = r["name"].split(" (")[0]
            pr = r["_profile"]
            e = np.asarray(pr["edges_cm"], float) * 10.0                   # mm
            phi = np.asarray(pr["all"], float)
            j = int(pr["j"])
            mu = float(pr["mu_nc"])
            other = [o for o in rs[1:] if o.get("phi_tot")]
            chk = (f" {other[0]['name'].split(' (')[0]} gives {other[0]['phi_tot']:.4g} /cm² there "
                   f"({100 * (other[0]['phi_tot'] / r['phi_tot'] - 1):+.2f} %)." if other
                   else " Single solver: not cross-checked.")
            b = D.NUREG_B_1MEV.get(p["material"], {}).get(round(float(p["r_mfp"]), 6))
            pub = f" Published (NUREG/CR-5740): {b:g}." if b is not None else ""
            vs.append(View(
                f"Flux around the source - computed ({nm})",
                lambda _k: self._flux_disc(p, e, phi, j, mu),
                labels=lambda _k: self._point_labels(p, r, e, j), fit=True,
                caption=(f"Computed by {nm} ({D.rad_histories(p):,} photons): the flux of all photons above 10 keV "
                         "around the source, averaged over spherical shells 0.1 mean free path thick, drawn on a plane "
                         f"through the source (log colour scale). At the green ring ({p['r_mfp']:g} mean free paths, "
                         f"{float(p['r_mfp']) / mu:.3g} cm) it is {r['phi_tot']:.4g} per cm² per source photon.{chk} "
                         f"There the exposure is {r.get('B_exp', float('nan')):.3g} times what the photons that never "
                         f"collided would give (the exposure buildup factor).{pub} Not drawn: electrons.")))
        vs.append(View("Model", lambda _k: self.geometry(p)))
        return vs

    def _flux_disc(self, p, e, phi, j, mu):
        """Shells as rings on the plane y = 0, each coloured by its flux; the source and the distance asked for."""
        th = np.linspace(0.0, 2.0 * math.pi, 145)
        R, TH = np.meshgrid(e, th, indexing="ij")
        X, Z = R * np.cos(TH), R * np.sin(TH)
        g = pv.StructuredGrid(X[:, :, None], np.zeros_like(X)[:, :, None], Z[:, :, None])
        vals = np.repeat(np.maximum(phi, 1e-300)[:, None], len(th) - 1, axis=1)
        g.cell_data["phi"] = vals.ravel(order="F")
        pos = phi[phi > 0]
        hi = float(pos.max()) if len(pos) else 1.0
        lo = max(float(pos.min()) if len(pos) else hi * 1e-9, hi * 1e-12)
        g.cell_data["phi"] = np.clip(g.cell_data["phi"], lo, hi)
        r_mm = 0.5 * (e[j] + e[j + 1])
        try:
            surf = g.extract_surface(algorithm="dataset_surface")
        except TypeError:                                   # older PyVista: no 'algorithm' keyword
            surf = g.extract_surface()
        return [field("flux", surf, "phi", (lo, hi), "Photon flux\nper source photon [1/cm²]",
                      cmap="inferno", cap=None, log=True),
                solid("source", sphere((0, 0, 0), max(0.02 * float(e[-1]), 1.0)), RED, in_bounds=False),
                self._ring("distance", r_mm, color="#7CFC00", width=3.0, y=-1.0)]

    def _point_labels(self, p, r, e, j):
        r_mm = 0.5 * (e[j] + e[j + 1])
        txt = [f"1 MeV source in {D.RAD_LABELS[p['material']].lower()}",
               f"{p['r_mfp']:g} mfp: flux {r['phi_tot']:.3g} /cm², buildup {r.get('B_exp', float('nan')):.3g}"]
        return [(0.0, 0.0, 0.08 * float(e[-1])), (r_mm * 0.71, 0.0, r_mm * 0.71)], txt

    # ------------------------------------------------------------------ graphs
    def _axis(self, p, r):
        """Fluence along the beam axis (cell centres in cm, mean, sd) from a code's map."""
        m = r["_map"]
        x = np.asarray(m["x"], float)
        zc = len(m["mean"]) // 2
        return 0.5 * (x[1:] + x[:-1]), np.asarray(m["mean"][zc], float), np.asarray(m["sd"][zc], float)

    def _axis_exact(self, p, r, mu_mm=None, mus=None):
        """Exact fluence of the particles that never interact, cell by cell along the beam axis (1/cm^2): the beam
        (from the source at x = -1 cm) averaged over each cell, / the cell's cross-section. mu_mm: one layer's
        attenuation (1/mm); None - every layer's (self._atten)."""
        m = r["_map"]
        x = np.asarray(m["x"], float)
        dz = float(m["z"][1] - m["z"][0])
        # mus: every layer's attenuation (1/cm) as the caller has it - from the solvers' own uncollided result at an
        # energy the NIST table lacks (found 2026-12-13: looked up again without it -> None -> the graph crashed)
        mus = [mu_mm * 10.0] if mu_mm is not None else (mus if mus is not None else self._atten(p)[0])
        out = []
        for xa, xb in zip(x[:-1], x[1:]):
            s = np.linspace(xa, xb, 401)
            I = np.where(s < -1.0, 0.0, np.exp(-self._tau(p, mus, np.clip(s, 0.0, None))))
            out.append(np.trapezoid(I, s) / (xb - xa) / (float(m["dy"]) * dz))
        return np.asarray(out)

    def _bar(self, p, out, key, label):
        """One output of every solver as bars, with the reference value if there is one."""
        lab0 = D.outputs(self.key, p)[key][0]

        def plot(ax, _k):
            rr = [r for r in ok_results(out) if r.get(key) is not None]
            ax.bar(range(len(rr)), [r[key] for r in rr], color=["#1f6fd1", "#e07b16", "#2e9d48", "#8a3fc4"][:len(rr)])
            ax.set_xticks(range(len(rr)))
            ax.set_xticklabels([r["name"] for r in rr], rotation=12, fontsize=8)
            ex = next((row[4] for row in out.get("rows", []) if row[0].startswith(lab0)), None)
            if ex is not None:
                ax.axhline(ex, color="black", ls="--", lw=1, label=f"reference {ex:.5g}")
            ax.set_ylabel(label)

        def series():
            rr = [r for r in ok_results(out) if r.get(key) is not None]
            return [(r["name"], ([0], [r[key]]), ("-", label)) for r in rr]
        return Graph(label + " by solver", plot, series)

    def graphs(self, p, out):
        if D.rad_is_point(p):
            return self._point_graphs(p, out)
        mus, src = self._atten(p, out)
        w = self._word(p)
        T = float(self._layer_x(p)[-1])
        one = len(D.rad_layers(p)) == 1
        xs = np.linspace(0, 2 * T, 200) if one else np.linspace(0, T, 300)
        Iex = (np.exp(-mus[0] * xs) if one else np.exp(-self._tau(p, mus, xs))) if mus is not None else None
        cut = "1 eV" if self._neutron(p) else "10 keV"

        def plot(ax, _k):
            if Iex is not None:
                ax.semilogy(xs, Iex, color="black", lw=1,
                            label=f"uncollided, exp(-{'' if one else 'Σ '}μ x) ({src})")
            if not one:
                for xi in self._layer_x(p)[1:-1]:
                    ax.axvline(xi, color="#7c8794", lw=0.8, ls=":")
            for i, r in enumerate(ok_results(out)):
                sd = r.get("_sd", {})
                ax.errorbar([T], [r["uncollided"]], yerr=[3 * sd.get("uncollided", 0)], fmt="o", capsize=4,
                            label=f"{r['name']}: uncollided")
                ax.errorbar([T * (1 + 0.02 * (i + 1))], [r["total"]], yerr=[3 * sd.get("total", 0)], fmt="s",
                            capsize=4, label=f"{r['name']}: all {w}s > {cut}")
            ax.set_xlabel("slab thickness [cm]" if one else "depth into the slab [cm] (dotted: faces between layers)")
            ax.set_ylabel(f"transmitted {w}s per source {w}")
        grs = [Graph("Transmission vs slab thickness" if one else "Transmission through the layers", plot,
                     lambda: [("exp(-mu x)", (xs, Iex), ("x [cm]", "T"))] if Iex is not None else [])]
        rs = self._computed(out)
        if rs:
            def plot_axis(ax, _k):
                for r in rs:
                    xc, m, s = self._axis(p, r)
                    ln, = ax.semilogy(xc, m, lw=1.4, label=f"{r['name'].split(' (')[0]} (all {w}s)")
                    ax.fill_between(xc, np.maximum(m - 2 * s, 1e-30), m + 2 * s, color=ln.get_color(), alpha=0.2)
                if mus is not None:
                    xc = self._axis(p, rs[0])[0]
                    ax.semilogy(xc, self._axis_exact(p, rs[0], mus=mus), "k--", lw=1,
                                label=f"exact: {w}s that never interact ({src})")
                lx = self._layer_x(p)
                for i, (mname, _t) in enumerate(D.rad_layers(p)):
                    ax.axvspan(lx[i], lx[i + 1], color=RAD_COLOURS.get(mname, "#7c8794"), alpha=0.15,
                               label=("slab" if one else D.RAD_LABELS.get(mname, mname)))
                ax.set_xlabel("distance along the beam [cm]")
                ax.set_ylabel(f"{w} fluence per source {w} [1/cm²]")

            def series_axis():
                ser = []
                for r in rs:
                    xc, m, s = self._axis(p, r)
                    ser.append((f"{r['name']} fluence", (xc, m), ("x [cm]", "fluence [1/cm2]")))
                    ser.append((f"{r['name']} 1 sigma", (xc, s), ("x [cm]", "sigma [1/cm2]")))
                if mus is not None:
                    xc = self._axis(p, rs[0])[0]
                    ser.append(("exact uncollided", (xc, self._axis_exact(p, rs[0], mus=mus)), ("x [cm]", "fluence [1/cm2]")))
                return ser
            grs.append(Graph("Fluence along the beam (both codes, ±2σ)", plot_axis, series_axis))
        grs.append(self._bar(p, out, "total", f"{w.capitalize()}s leaving the back face (per {w})"))
        return grs

    def _point_graphs(self, p, out):
        rs = [r for r in ok_results(out) if r.get("_profile")]
        m = p["material"]

        def prof(r):
            pr = r["_profile"]
            rc = np.asarray(pr["r_cm"], float)
            return rc, rc * float(pr["mu_nc"]), pr

        def plot_flux(ax, _k):
            for r in rs:
                rc, n, pr = prof(r)
                a = 4.0 * math.pi * rc ** 2
                nm = r["name"].split(" (")[0]
                ln, = ax.semilogy(n[1:], (a * np.asarray(pr["all"]))[1:], lw=1.4, label=f"{nm}: all photons > 10 keV")
                ax.semilogy(n[1:], (a * np.asarray(pr["full"]))[1:], ":", color=ln.get_color(), lw=1.4,
                            label=f"{nm}: uncollided (still 1 MeV)")
            if rs:
                rc, n, pr = prof(rs[0])
                ax.semilogy(n[1:], (4.0 * math.pi * rc ** 2 * np.asarray(pr["exact_unc"]))[1:], "k--", lw=1,
                            label="exact uncollided, exp(-μr)")
            ax.axvline(float(p["r_mfp"]), color="#2e9d48", lw=1, label="the distance asked for")
            ax.set_xlabel("distance from the source [mean free paths]")
            ax.set_ylabel("4πr² × flux per source photon")

        def series_flux():
            ser = []
            for r in rs:
                rc, n, pr = prof(r)
                ser.append((f"{r['name']} flux all", (rc, pr["all"]), ("r [cm]", "flux [1/cm2]")))
                ser.append((f"{r['name']} flux uncollided", (rc, pr["full"]), ("r [cm]", "flux [1/cm2]")))
            if rs:
                rc, n, pr = prof(rs[0])
                ser.append(("exact uncollided", (rc, pr["exact_unc"]), ("r [cm]", "flux [1/cm2]")))
            return ser

        def plot_b(ax, _k):
            for r in rs:
                rc, n, pr = prof(r)
                if "B_exp" not in pr:
                    continue
                B, s = np.asarray(pr["B_exp"]), np.asarray(pr["B_exp_sd"])
                ln, = ax.plot(n[1:], B[1:], lw=1.4, label=r["name"].split(" (")[0])
                ax.fill_between(n[1:], (B - 2 * s)[1:], (B + 2 * s)[1:], color=ln.get_color(), alpha=0.2)
            pub = D.NUREG_B_1MEV.get(m, {})
            ax.plot(list(pub), list(pub.values()), "ko", ms=5, label="NUREG/CR-5740 (published)")
            gw = D.GW_B_1MEV.get(m, {})
            ax.plot(list(gw), list(gw.values()), "k^", ms=5, mfc="none", label="Goldstein-Wilkins 1954 (published)")
            ax.axvline(float(p["r_mfp"]), color="#2e9d48", lw=1, label="the distance asked for")
            ax.set_xlabel("distance from the source [mean free paths]")
            ax.set_ylabel("exposure buildup factor")

        def series_b():
            ser = [(r["name"], (prof(r)[1], r["_profile"]["B_exp"]), ("r [mfp]", "B exposure"))
                   for r in rs if "B_exp" in r["_profile"]]
            pub = D.NUREG_B_1MEV.get(m, {})
            ser.append(("NUREG/CR-5740", (list(pub), list(pub.values())), ("r [mfp]", "B exposure")))
            return ser
        grs = []
        if rs:
            grs.append(Graph("Flux vs distance (both codes, exact uncollided)", plot_flux, series_flux))
            grs.append(Graph("Exposure buildup factor vs distance (both codes, published)", plot_b, series_b))
        grs.append(self._bar(p, out, "phi_tot", "Flux at the distance (per photon) [1/cm²]"))
        return grs


# ======================================================================= magnetics (coil, optional core)
class MagneticsSpec(SystemsSpec):
    key, short, icon, study_name = "magnetics", "Magnetics", "magnet", "Coil 1"
    names = {"mag_getdp": ("GetDP", "GetDP finite elements (vector potential, first order), axisymmetric - needs WSL "
                                    "(no Windows build could be obtained)"),
             "mag_fenicsx": ("FEniCSx", "FEniCSx finite elements (vector potential, second order), axisymmetric "
                                        "(Windows solver pack, or WSL)"),
             "mag_skfem": ("scikit-fem", "scikit-fem finite elements (vector potential, second order), axisymmetric, "
                                         "in SolverStudio itself - with FEniCSx the pair that runs without WSL")}

    def __init__(self):
        mm = dict(lo=0.0, hi=1e5, dec=3)
        super().__init__({"r1_mm": dict(lo=0.01, hi=1e5, dec=3), "r2_mm": dict(lo=0.02, hi=1e5, dec=3),
                          "h_mm": dict(lo=0.01, hi=1e5, dec=3), "NI": dict(lo=-1e9, hi=1e9, dec=2, step=100),
                          "core_r_mm": mm, "core_h_mm": mm, "mu_r": dict(lo=1, hi=1e6, dec=1, step=100),
                          "z_probe_mm": dict(lo=-1e5, hi=1e5, dec=3)})
        self.groups = [
            Group("coil", "Coil", "magnet", ["r1_mm", "r2_mm", "h_mm"],
                  lambda p: f"inner r {p['r1_mm']:g} mm, outer r {p['r2_mm']:g} mm, {p['h_mm']:g} mm long"),
            Group("current", "Current", "load", ["NI"], lambda p: f"{p['NI']:g} ampere-turns"),
            Group("core", "Core", "material", ["core_r_mm", "core_h_mm", "mu_r"],
                  lambda p: "air core" if p["core_r_mm"] <= 0 or p["core_h_mm"] <= 0 else
                  f"iron core Ø{2 * p['core_r_mm']:g} x {p['core_h_mm']:g} mm, relative permeability {p['mu_r']:g}",
                  note="Radius or length 0 = air core. The core is linear (no saturation)."),
            Group("probe", "Probe", "probe", ["z_probe_mm"],
                  lambda p: f"on the axis, {p['z_probe_mm']:g} mm from the coil's centre"),
        ]

    def check(self, p):
        out = []
        if p["r2_mm"] <= p["r1_mm"]:
            out.append("The coil's outer radius must be larger than its inner radius.")
        if p["core_r_mm"] > 0 and p["core_h_mm"] > 0 and p["core_r_mm"] >= p["r1_mm"]:
            out.append("The core must fit inside the coil (core radius below the coil's inner radius).")
        rout = 12.0 * max(p["r2_mm"], p["h_mm"] / 2, p["core_h_mm"] / 2)        # the computed air region (as _mag_dir)
        if abs(p["z_probe_mm"]) >= 0.9 * rout:
            out.append(f"The probe must be within {0.9 * rout:.4g} mm of the coil's centre (the computed air region).")
        return out

    def geometry(self, p):
        r1, r2, h = p["r1_mm"], p["r2_mm"], p["h_mm"]
        sh = [solid("coil", ring((0, 0, 0), (0, 0, 1), r1, r2, h), COPPER)]
        if p["core_r_mm"] > 0 and p["core_h_mm"] > 0:
            sh.append(solid("core", cylinder((0, 0, 0), (0, 0, 1), p["core_r_mm"], p["core_h_mm"]), IRON))
        zr = max(h, p["core_h_mm"], abs(p["z_probe_mm"]) * 1.1) * 0.9
        sh.append(line_shape("axis", [(0, 0, -zr), (0, 0, zr)], color="#8a94a0", width=1.5))
        sh.append(solid("probe", sphere((0, 0, p["z_probe_mm"]), 0.04 * r2), RED, in_bounds=False))
        return sh

    def air_core(self, p):
        return not (p["core_r_mm"] > 0 and p["core_h_mm"] > 0 and p["mu_r"] != 1.0)

    def coil_field(self, p, pts_mm, n_r=8, n_z=24):
        """Flux density (T) of the winding (uniform current density) at points (mm), as n_r x n_z current loops with
        Magpylib (SI units: a coil's field depends on its absolute size). Air core only."""
        import magpylib as magpy
        r1, r2, h = p["r1_mm"] / 1000, p["r2_mm"] / 1000, p["h_mm"] / 1000
        rs = r1 + (np.arange(n_r) + 0.5) * (r2 - r1) / n_r
        zs = -h / 2 + (np.arange(n_z) + 0.5) * h / n_z
        coll = magpy.Collection(*[magpy.current.Circle(current=p["NI"] / (n_r * n_z), diameter=2 * r_, position=(0, 0, z_))
                                  for r_ in rs for z_ in zs])
        return np.asarray(coll.getB(np.asarray(pts_mm, float).reshape(-1, 3) / 1000.0)).reshape(-1, 3)

    def views(self, p, out):
        rr = ok_results(out)

        def labels(_k):
            if not rr:
                return [], []
            b0 = np.mean([r["B0"] for r in rr if r.get("B0") is not None])
            bz = np.mean([r["Bz"] for r in rr if r.get("Bz") is not None])
            return ([(0, 0, 0), (0, 0, p["z_probe_mm"])],
                    [f"centre: {b0:.4g} mT ({b0 * 10:.4g} G)", f"probe: {bz:.4g} mT ({bz * 10:.4g} G)"])
        vs = [View("Model with the flux density at the centre and the probe (mean of the solvers)",
                   lambda _k: self.geometry(p), labels=labels)]
        fm = out.get("_coil_map")
        if fm is not None:
            gx, gz, G, lines = fm
            fmap = field_map_shapes(gx, gz, G, lines)
            vs.insert(0, View("Field around the coil: |B| in gauss and field lines (analytic, air core - an "
                              "illustration; the verdict is the solvers')", lambda _k: self.geometry(p) + fmap,
                              labels=labels))
        return vs

    def solve(self, p, workdir, disabled, progress):
        out = super().solve(p, workdir, disabled, progress)
        if self.air_core(p) and out.get("status") != "error":
            try:                                        # the picture of the field (the solvers report numbers)
                ext = 1.8 * max(p["r2_mm"], p["h_mm"] / 2)
                gx = gz = np.linspace(-ext, ext, 121)
                X, Z = np.meshgrid(gx, gz, indexing="ij")
                G = self.coil_field(p, np.c_[X.ravel(), np.zeros(X.size), Z.ravel()]).reshape(len(gx), len(gz), 3)
                xs = np.linspace(-0.9 * p["r1_mm"], 0.9 * p["r1_mm"], 9)
                seeds = np.c_[xs, np.zeros(len(xs))]
                lines = trace_lines(gx, gz, G, np.r_[seeds, seeds], np.r_[np.ones(len(xs)), -np.ones(len(xs))])
                out["_coil_map"] = (gx, gz, G, lines)
            except Exception as e:  # noqa: BLE001 - a missing picture is not a failed run
                out.setdefault("notes", []).append(f"field picture not drawn: {e}")
        return out

    def graphs(self, p, out):
        z = np.linspace(-3 * max(p["h_mm"], p["r2_mm"]), 3 * max(p["h_mm"], p["r2_mm"]), 301)
        ex = None
        if not (p["core_r_mm"] > 0 and p["core_h_mm"] > 0 and p["mu_r"] != 1.0):
            ex = np.array([D.mag_exact(dict(p, z_probe_mm=float(zz)))["Bz"] for zz in z])

        def plot(ax, _k):
            if ex is not None:
                ax.plot(z, ex * 10, color="black", lw=1, label="exact (air core)")
            for r in ok_results(out):
                ax.plot([0, p["z_probe_mm"]], [r["B0"] * 10, r["Bz"] * 10], "o", ms=7, label=r["name"])
            ax.set_xlabel("distance along the axis from the coil's centre [mm]")
            ax.set_ylabel("flux density Bz [gauss]   (1 mT = 10 G)")
        return [Graph("Gauss along the axis", plot,
                      lambda: [("exact", (z, ex * 10), ("z [mm]", "Bz [G]"))] if ex is not None else []),
                self.bar_graph(out, "W", "Stored magnetic energy [J]")]


# ======================================================================= optics (lens ray tracing)
class LensTable:
    """Custom part of the Lens panel: the prescription table (radius, thickness, material) and the stop."""

    def __new__(cls, ws, panel):
        from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QTableWidget, QTableWidgetItem, QPushButton,
                                       QHeaderView, QSpinBox, QLabel)

        class _W(QWidget):
            def __init__(self):
                super().__init__()
                lay = QVBoxLayout(self)
                lay.setContentsMargins(0, 0, 0, 0)
                lay.addWidget(QLabel("<b>Prescription</b> (object at infinity; surfaces in order)"))
                self.tbl = QTableWidget(0, 3)
                self.tbl.setHorizontalHeaderLabels(["Radius [mm]\n(0 = flat)", "Thickness to next [mm]",
                                                    "Material after\n(air, N-BK7, or n)"])
                self.tbl.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
                self.tbl.setMinimumHeight(180)
                for srf in ws.p["surfaces"]:
                    self._row(srf)
                lay.addWidget(self.tbl)
                row = QHBoxLayout()
                for text, slot in (("Add surface", lambda: self._row({"radius": 0.0, "thickness": 10.0,
                                                                       "material": "air"})),
                                   ("Remove last", self._remove)):
                    b = QPushButton(text)
                    b.clicked.connect(slot)
                    row.addWidget(b)
                lay.addLayout(row)
                r2 = QHBoxLayout()
                r2.addWidget(QLabel("Aperture stop on surface #"))
                self.stop = QSpinBox()
                self.stop.setRange(1, 99)
                self.stop.setValue(int(ws.p["stop"]) + 1)
                self.stop.valueChanged.connect(panel._preview)
                r2.addWidget(self.stop)
                r2.addStretch(1)
                lay.addLayout(r2)
                self.tbl.itemChanged.connect(lambda _it: panel._preview())

            def _row(self, srf):
                self.tbl.blockSignals(True)
                r = self.tbl.rowCount()
                self.tbl.insertRow(r)
                for c, k in enumerate(("radius", "thickness", "material")):
                    self.tbl.setItem(r, c, QTableWidgetItem(str(srf[k])))
                self.tbl.blockSignals(False)
                panel._preview()

            def _remove(self):
                if self.tbl.rowCount() > 2:
                    self.tbl.removeRow(self.tbl.rowCount() - 1)
                    panel._preview()

            def values(self):
                surf = []
                for r in range(self.tbl.rowCount()):
                    try:
                        rad = float(self.tbl.item(r, 0).text())
                        th = float(self.tbl.item(r, 1).text())
                    except (AttributeError, ValueError):
                        raise ValueError(f"Surface {r + 1}: radius and thickness must be numbers.")
                    mat = (self.tbl.item(r, 2).text() if self.tbl.item(r, 2) else "").strip() or "air"
                    surf.append({"radius": rad, "thickness": th, "material": mat})
                return {"surfaces": surf, "stop": self.stop.value() - 1}
        return _W()


class OpticsSpec(Spec):
    key, short, icon, study_name = "optics", "Optics", "lens", "Lens 1"
    title = "Optics: lens ray tracing (object at infinity)"

    def __init__(self):
        from ..modules.optics import core
        self.core = core
        st = core.OpticsStudy()
        self.meta = {"epd": Meta("Entrance pupil diameter", st.epd, "mm", 0.001, 1e5, 3),
                     "wavelength_nm": Meta("Wavelength", st.wavelength_nm, "nm", 200, 20000, 2, 10),
                     "field_deg": Meta("Field angle (both tracers trace this field point)", st.field_deg, "°", -89, 89, 3)}
        self._surf0, self._stop0 = [dict(x) for x in st.surfaces], st.stop
        self.groups = [
            Group("lens", "Lens", "lens", [], self._lens_summary, widget=LensTable,
                  reset=lambda p, d: p.update(surfaces=[dict(x) for x in d["surfaces"]], stop=d["stop"])),
            Group("system", "System", "aperture", ["epd", "wavelength_nm", "field_deg"],
                  lambda p: f"pupil Ø{p['epd']:g} mm, {p['wavelength_nm']:g} nm"),
        ]

    def defaults(self):
        d = super().defaults()
        d["surfaces"] = [dict(x) for x in self._surf0]
        d["stop"] = self._stop0
        return d

    @staticmethod
    def _lens_summary(p):
        n_el = sum(1 for s_ in p["surfaces"][:-1] if str(s_["material"]).strip().lower() != "air")
        return f"{n_el} element{'s' if n_el != 1 else ''}, {len(p['surfaces'])} surfaces, stop on surface {p['stop'] + 1}"

    def check(self, p):
        out = []
        surf = p["surfaces"]
        if len(surf) < 2:
            out.append("A lens needs at least two surfaces.")
        if not (0 <= p["stop"] < len(surf)):
            out.append("The stop must be one of the surfaces.")
        import math as _m
        glass = False
        for i, s_ in enumerate(surf):
            # "inf" / "nan" parse as numbers but give the tracers NaN geometry (found 2026-12-13)
            if not _m.isfinite(float(s_["radius"] or 0.0)) or not _m.isfinite(float(s_["thickness"])):
                out.append(f"Surface {i + 1}: radius and thickness must be finite numbers (radius 0 = flat).")
        for i, s_ in enumerate(surf[:-1]):
            if s_["thickness"] <= 0:
                out.append(f"Surface {i + 1}: the thickness to the next surface must be positive.")
            m = str(s_["material"]).strip()
            n = self.core._num(m)
            if n is not None and n < 1.0:
                out.append(f"Surface {i + 1}: a refractive index must be at least 1.")
            glass |= n is None and m.lower() != "air"
        if glass and not (300.0 <= p["wavelength_nm"] <= 2500.0):
            # catalogue glasses: the Schott dispersion data hold about 0.3 - 2.5 um; outside it both tracers would
            # extrapolate the same formula and agree on a wrong index (found 2026-12-13)
            out.append("Catalogue glasses have dispersion data from 300 to 2500 nm: choose a wavelength in that range "
                       "(or enter refractive indices as numbers).")
        return out

    def report_extra(self, p):
        """The lens prescription for the report: [(label, value)]."""
        rows = []
        for i, s_ in enumerate(p["surfaces"]):
            r = float(s_["radius"] or 0.0)
            rows.append((f"Surface {i + 1}" + (" (stop)" if i == p["stop"] else ""),
                         f"radius {'flat' if r == 0 else f'{r:g} mm'}, thickness {float(s_['thickness']):g} mm, "
                         f"then {s_['material']}"))
        return rows

    def solver_list(self):
        return [("Optiland", "Optiland ray tracer (real rays)"), ("ray-optics", "ray-optics ray tracer (independent)")]

    def study(self, p):
        st = self.core.OpticsStudy()
        st.surfaces, st.stop, st.epd = [dict(x) for x in p["surfaces"]], int(p["stop"]), p["epd"]
        st.wavelength_nm, st.field_deg = p["wavelength_nm"], p["field_deg"]
        return st

    def solve(self, p, workdir, disabled, progress):
        st = self.study(p)
        res, notes = [], []
        for name, f in self.core.SOLVERS.items():
            if name in disabled:
                continue
            progress(f"Tracing rays with {name} ...")
            try:
                r = f(st)
                r["name"] = r.get("solver", name)
                res.append(r)
            except Exception as e:  # noqa: BLE001
                res.append({"name": name, "error": f"{type(e).__name__}: {e}"})
        ok = [r for r in res if "error" not in r]
        if not ok:
            return {"status": "error", "error": "; ".join(r["error"] for r in res)}
        status, names, rows = self.core.verdict(ok)
        rows = [(lab, vals, sp, tol, None) for lab, vals, sp, tol in rows]
        return {"status": status, "res": res, "rows": rows, "names": names, "notes": notes,
                "detail": ", ".join(names)}

    # ---- geometry
    @staticmethod
    def _sag(R, r):
        if not R:
            return np.zeros_like(r)
        return R - np.sign(R) * np.sqrt(np.maximum(R * R - r * r, 0.0))

    def _layout(self, p, bfl=None):
        z, zs = 0.0, []
        for s_ in p["surfaces"]:
            zs.append(z)
            z += s_["thickness"]
        z_img = zs[-1] + (bfl if bfl is not None else p["surfaces"][-1]["thickness"])
        return zs, z_img

    def geometry(self, p, bfl=None, sd=None):
        surf = p["surfaces"]
        zs, z_img = self._layout(p, bfl)
        sd0 = sd if sd is not None else 0.6 * p["epd"]
        sh = []
        for i in range(len(surf) - 1):
            m = str(surf[i]["material"]).strip().lower()
            if m == "air":
                continue
            R1, R2 = surf[i]["radius"], surf[i + 1]["radius"]
            t = surf[i]["thickness"]
            lim = [0.97 * abs(R) for R in (R1, R2) if R]
            a = min([sd0 * 1.08] + lim)
            for _ in range(60):                      # keep a positive edge thickness
                rr = np.array([a])
                if t + self._sag(R2, rr)[0] - self._sag(R1, rr)[0] > 0.03 * t:
                    break
                a *= 0.95
            r = np.linspace(0.0, a, 48)
            z1, z2 = zs[i] + self._sag(R1, r), zs[i + 1] + self._sag(R2, r)
            prof = np.vstack([np.c_[r, np.zeros_like(r), z1], np.c_[r[::-1], np.zeros_like(r), z2[::-1]]])
            lens = pv.lines_from_points(prof).extrude_rotate(resolution=96, capping=False).clean(tolerance=1e-9)
            lens = lens.triangulate().clean()
            sh.append(solid(f"element{i}", lens, GLASS, opacity=0.55, cap_color="#6fb6cf"))
        st = int(p["stop"])
        if 0 <= st < len(surf):
            ri = 0.5 * p["epd"]
            ro = ri * 1.3 + 0.5
            sh.append(solid("stop", ring((0, 0, zs[st]), (0, 0, 1), ri, ro, 0.15), "#6b7682", opacity=0.8,
                            in_bounds=False))
        hw = max(0.8 * p["epd"], 2.0)
        sh.append(solid("image", box(-hw, hw, -hw, hw, z_img - 0.1, z_img + 0.1), "#5d6875", opacity=0.5, cap=None))
        z0 = -0.25 * max(z_img, 10.0)
        sh.append(line_shape("axis", [(0, 0, z0), (0, 0, z_img + 0.1 * max(z_img, 10.0))], color="#8a94a0", width=1.2))
        return sh

    def camera(self):
        return (-1.0, 0.45, -0.3), (0.0, 1.0, 0.0)         # side view: the optical axis (z) runs to the right

    def views(self, p, out):
        r = next((x for x in ok_results(out) if "fan_z" in x), None)
        if r is None:
            return [View("Model", lambda _k: self.geometry(p))]
        bfl = r.get("bfl")
        z, y = np.asarray(r["fan_z"], float), np.asarray(r["fan_y"], float)
        sd = float(np.nanmax(np.abs(y))) if y.size else None
        zs, z_img = self._layout(p, bfl)
        z0 = -0.25 * max(z_img, 10.0)
        # the incoming rays at the field angle, as long as on the axis (review 2026-12-24: drawn parallel to the axis
        # whatever the field). Optiland's sign: a field angle of +θ sends the rays towards +y (M / N = tan θ before
        # the first surface).
        th = math.radians(float(p.get("field_deg", 0.0) or 0.0))
        rays = []
        for j in range(z.shape[1]):
            seg = z[0, j] - z0
            pts = np.c_[np.zeros(z.shape[0] + 1), np.r_[y[0, j] - seg * math.sin(th), y[:, j]],
                        np.r_[z[0, j] - seg * math.cos(th), z[:, j]]]
            ok = np.all(np.isfinite(pts), axis=1)
            if ok.sum() >= 2:
                rays.append(line_shape(f"ray{j}", pts[ok], color=RED, width=1.6))

        def shapes(_k):
            return self.geometry(p, bfl=bfl, sd=sd) + rays
        return [View(f"Rays (Optiland, meridional fan) - EFL {r['efl']:.5g} mm", shapes),
                View("Model", lambda _k: self.geometry(p, bfl=bfl, sd=sd))]

    def graphs(self, p, out):
        r = next((x for x in ok_results(out) if "fan_z" in x), None)
        if r is None:
            return []
        z, y = np.asarray(r["fan_z"], float), np.asarray(r["fan_y"], float)

        def plot(ax, _k):
            for j in range(z.shape[1]):
                ax.plot(z[:, j], y[:, j], color="#d32f2f", lw=0.8)
            ax.set_xlabel("z [mm]")
            ax.set_ylabel("y [mm]")
            ax.set_title(f"Ray fan (Optiland), EFL {r['efl']:.5g} mm")
        return [Graph("Ray fan", plot, lambda: [(f"ray {j + 1}", (z[:, j], y[:, j]), ("z [mm]", "y [mm]"))
                                                for j in range(z.shape[1])])]


# ======================================================================= free surface (SPH, 2-D dam break)
class SphSpec(Spec):
    key, short, icon, study_name = "sph", "Free surface (SPH)", "velocity", "Tank 1"
    title = "Free surface: 2-D water column released in a tank (SPH)"
    reference = "the area of the water column as drawn (none of it may be lost)"
    fineness = "How fine is fine enough: run it again with half the particle spacing and compare."
    # what the verdict covers (2026-12-25: VERIFIED stood over the whole animation, the splash at the wall included)
    COVERS = ["Compared: how far the front of the water has come until it reaches a wall, and when it gets there. What "
              "happens after that - the splash, the wave that runs back - is shown but not checked, and neither is the "
              "height of the water.",
              "This study gives no pressures and no forces on the walls. The liquid is water (1000 kg/m³)."]

    def __init__(self):
        from ..modules.sph import core
        self.core = core
        st = core.SphStudy()
        m = lambda lab, k, lo, hi, dec, step=0.1, unit="m": Meta(lab, getattr(st, k), unit, lo, hi, dec, step)  # noqa: E731
        self.meta = {"tank_l": m("Tank length", "tank_l", 0.1, 100, 3), "tank_h": m("Tank height", "tank_h", 0.1, 100, 3),
                     "block_x0": m("Water column: left edge", "block_x0", 0, 100, 3),
                     "block_w": m("Water column: width", "block_w", 0.01, 100, 3),
                     "block_h": m("Water column: height", "block_h", 0.01, 100, 3),
                     "dx": m("Particle spacing", "dx", 0.001, 1, 4, 0.005),
                     "tf": m("End time", "tf", 0.01, 100, 3, unit="s"),
                     "out_dt": m("Output interval", "out_dt", 0.001, 10, 4, 0.005, unit="s")}
        self.groups = [
            Group("tank", "Tank", "body", ["tank_l", "tank_h"], lambda p: f"{p['tank_l']:g} x {p['tank_h']:g} m (2-D)",
                  note="A 2-D vertical slice: the tank's walls and floor are fixed; the top is open."),
            Group("water", "Water column", "velocity", ["block_x0", "block_w", "block_h"],
                  lambda p: f"{p['block_w']:g} x {p['block_h']:g} m at x = {p['block_x0']:g} m, released from rest",
                  note="Water, 1000 kg/m³ - no other liquid. The study shows where it goes; it gives no pressures and "
                       "no forces on the walls."),
            Group("particles", "Particles", "mesh", ["dx"],
                  lambda p: f"spacing {p['dx']:g} m (about {int(p['block_w'] / p['dx']) * int(p['block_h'] / p['dx']):,} "
                            "fluid particles)"),
            Group("time", "Time", "graph", ["tf", "out_dt"], lambda p: f"{p['tf']:g} s, output every {p['out_dt']:g} s",
                  note="The two solvers are compared until the water reaches a wall. What comes after that is shown but "
                       "not checked."),
        ]

    def check(self, p):
        out = []
        if p["block_x0"] + p["block_w"] > p["tank_l"] + 1e-9 or p["block_h"] > p["tank_h"]:
            out.append("The water column must fit inside the tank.")
        elif not self.core.sides(self.study(p)):
            out.append("The water column fills the tank from wall to wall, so nothing would flow: make the column "
                       "narrower or the tank longer.")
        if min(p["block_w"], p["block_h"]) < 4 * p["dx"]:
            out.append("The particle spacing must be at most 1/4 of the water column's width and height.")
        if p["out_dt"] > p["tf"]:
            out.append("The output interval is longer than the run.")
        n = (p["block_w"] / p["dx"]) * (p["block_h"] / p["dx"])
        if n > 2_000_000:
            out.append(f"About {n:,.0f} fluid particles at this spacing - more than this program runs (2,000,000). "
                       f"Use a spacing of {(p['block_w'] * p['block_h'] / 2e6) ** 0.5 * 1.01:.3g} m or more.")
        if p["tf"] / p["out_dt"] > 5000:
            out.append(f"{p['tf'] / p['out_dt']:,.0f} output frames - use an output interval of {p['tf'] / 5000:.3g} s "
                       "or more.")
        return out

    def solver_list(self):
        # all four engines; a new study has only the pair it will use switched on (SphWorkspace: core.default_off).
        # The note under each says plainly which run without WSL.
        have = set(self.core.available())
        known = self.core.wsl_known()            # the WSL engines are only marked once WSL has been asked
        return [(n, self.core.DESCRIBE[n] + ("" if n in have or (n in self.core.WSL_ENGINES and known is None)
                                             else " (not installed on this PC)"))
                for n in self.core.ENGINES]

    def missing(self, disabled):
        if not self.core.plan(disabled):
            return ["none of the free-surface engines switched on is installed. Without WSL this study runs on "
                    "SPlisHSPlasH (Windows solver pack) and SolverStudio SPH; DualSPHysics and PySPH need WSL "
                    "(Help > Install the solver pack)"]
        return []

    def study(self, p):
        return self.core.SphStudy(**{k: float(p[k]) for k in self.meta})

    def solve(self, p, workdir, disabled, progress):
        import os
        st = self.study(p)
        res, errs = [], []
        for nm in self.core.plan(disabled):               # the first two installed engines that are switched on
            progress(f"Running {nm} ...")
            try:
                res.append(self.core.SOLVERS[nm](st, os.path.join(workdir, nm)))
            except Exception as e:  # noqa: BLE001
                errs.append(f"{nm}: {e}")
        if not res:
            return {"status": "error", "error": "; ".join(errs) or "no engine ran"}
        status, rows, hist = self.core.compare(res, st)
        names = [r["solver"] for r in res]
        for r in res:
            r["name"] = r["solver"]
        exact = {self.core.WATER: st.block_w * st.block_h, self.core.LOST: 0.0}
        rows2 = [(k, [a, b], sp, tol, exact.get(k)) for k, a, b, sp, tol in rows]
        worst = [sp / tol for *_x, sp, tol in rows if sp is not None]      # (a one-sided wall arrival has none)
        return {"status": status, "res": res, "rows": rows2, "names": names, "notes": errs + self.COVERS, "hist": hist,
                "detail": ", ".join(names) + (f"; largest difference / tolerance {max(worst):.2g}" if worst else "")}

    def camera(self):
        return (0.25, -1.0, 0.3), (0.0, 0.0, 1.0)          # from the front: the tank's 2-D plane faces the viewer

    def geometry(self, p, water=True):
        L, H = p["tank_l"] * 1000, p["tank_h"] * 1000
        t = 0.012 * max(L, H)
        dep = 0.08 * L
        sh = [solid("floor", box(-t, L + t, -dep / 2, dep / 2, -t, 0), WALL, opacity=0.6),
              solid("left", box(-t, 0, -dep / 2, dep / 2, 0, H), WALL, opacity=0.35, cap=None),
              solid("right", box(L, L + t, -dep / 2, dep / 2, 0, H), WALL, opacity=0.35, cap=None)]
        if water:
            x0, w, h = p["block_x0"] * 1000, p["block_w"] * 1000, p["block_h"] * 1000
            sh.append(solid("water", box(x0, x0 + w, -dep / 2 + 0.5, dep / 2 - 0.5, 0, h), WATER, opacity=0.8))
        return sh

    def views(self, p, out):
        vs = []
        for r in ok_results(out):
            t = np.asarray(r["t"], float)
            n = len(t)

            def shapes(k, r=r):
                pts = np.c_[np.asarray(r["x"][k], float) * 1000, np.zeros(len(r["x"][k])), np.asarray(r["z"][k], float) * 1000]
                cloud = pv.PolyData(pts)
                return self.geometry(p, water=False) + [{"name": "particles", "mesh": cloud, "cap": None,
                                                         "style": dict(color=WATER, point_size=4,
                                                                       render_points_as_spheres=True)}]
            vs.append(View(f"Particles ({r['solver']})", shapes, frames=n, start=n // 2,
                           frame_text=lambda k, t=t: f"t = {t[k]:.3f} s"))
        return vs or [View("Model", lambda _k: self.geometry(p))]

    def graphs(self, p, out):
        hist = out.get("hist") or {}

        def plot(ax, _k):
            for nm, (t, fr) in hist.items():
                ax.plot(t, fr, label=nm)
            ax.set_xlabel("time [s]")
            ax.set_ylabel("surge front [m]")
        return [Graph("Surge front vs time", plot,
                      lambda: [(nm, (t, fr), ("t [s]", "front [m]")) for nm, (t, fr) in hist.items()])]


# ======================================================================= permanent magnets
# Remanence Br (T) of common grades, from the makers' datasheets (docs/research_ui_conventions.md): Arnold Magnetic
# Technologies N42 / N52 (nominal), Recoma 20 / 28 (typical), cast AlNiCo brochure; Eclipse Magnetics ferrite sheet
MAGNET_GRADES = {
    "NdFeB N42": (1.315, "Arnold N42 datasheet, Br nominal 1.315 T (1.28-1.35)"),
    "NdFeB N52": (1.45, "Arnold N52 datasheet, Br nominal 1.45 T (1.42-1.48)"),
    "SmCo5 (Recoma 20)": (0.90, "Arnold Recoma 20, Br typical 0.90 T"),
    "Sm2Co17 (Recoma 28)": (1.10, "Arnold Recoma 28, Br typical 1.10 T"),
    "Ferrite C5 / Y30": (0.380, "Eclipse Magnetics ferrite datasheet, Br 0.380 T"),
    "Ferrite C8 / Y30H-1": (0.385, "Eclipse Magnetics ferrite datasheet, Br 0.385 T"),
    "Ferrite Y35": (0.44, "Eclipse Magnetics ferrite datasheet, Br 0.43-0.45 T (middle)"),
    "AlNiCo 5 (cast)": (1.25, "Arnold cast AlNiCo brochure, Br 1.25 T"),
    "AlNiCo 8B (cast)": (0.83, "Arnold cast AlNiCo brochure, Br 0.83 T"),
    "Custom": (None, "your own remanence"),
}
GAUSS = 1e4                      # 1 T = 10 000 G


class MagnetSpec(Spec):
    """A permanent magnet in air: Magpylib (exact analytic field of an ideal magnet) and a 3-D finite-element model
    (modules/magnetics/pm_fem.py, scikit-fem) - the field around it and the flux density along its axis, in gauss."""
    key, short, icon, study_name = "magnet", "Permanent magnet", "magnet", "Magnet 1"
    title = "Permanent magnet in air: the field around it and along its axis (gauss)"
    DIST = (0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0)

    def __init__(self):
        g = list(MAGNET_GRADES)
        self.meta = {
            "shape": Meta("Shape", "cylinder", choices=["cylinder", "ring", "block"],
                          labels={"cylinder": "Cylinder / disc", "ring": "Ring", "block": "Block"}),
            "d_mm": Meta("Diameter (outer)", 10.0, "mm", 0.01, 1e4, 3, 1.0),
            "di_mm": Meta("Hole diameter (ring)", 5.0, "mm", 0.0, 1e4, 3, 1.0),
            "L_mm": Meta("Length (block)", 10.0, "mm", 0.01, 1e4, 3, 1.0),
            "W_mm": Meta("Width (block)", 10.0, "mm", 0.01, 1e4, 3, 1.0),
            "t_mm": Meta("Thickness (along the magnetisation)", 5.0, "mm", 0.01, 1e4, 3, 1.0),
            "grade": Meta("Grade", "NdFeB N42", choices=g, labels={k: (k if v is None else f"{k} (Br {v:g} T)")
                                                                   for k, (v, _s) in MAGNET_GRADES.items()}),
            "Br_T": Meta("Remanence Br (Custom grade)", 1.2, "T", 0.01, 2.0, 4, 0.05),
            "zmax_mm": Meta("Measure out to (from the north face)", 50.0, "mm", 0.1, 1e5, 2, 5.0),
            "level": Meta("Finite-element mesh", 2, choices=[1, 2, 3],
                          labels={1: "Coarse (fast)", 2: "Normal", 3: "Fine (slow)"}),
        }
        self.groups = [
            Group("magnet", "Magnet", "magnet", ["shape", "d_mm", "di_mm", "L_mm", "W_mm", "t_mm"], self._shape_text,
                  note="Magnetised through its thickness (axis Z): the north pole faces +Z.",
                  visible=lambda p, k: {"d_mm": p["shape"] != "block", "di_mm": p["shape"] == "ring",
                                        "L_mm": p["shape"] == "block", "W_mm": p["shape"] == "block"}.get(k, True)),
            Group("material", "Material", "material", ["grade", "Br_T"], self._mat_text,
                  visible=lambda p, k: k != "Br_T" or p["grade"] == "Custom",
                  note=lambda p: ("Rigid magnetisation (recoil permeability 1), as the analytic formulas assume; real "
                                  "NdFeB, SmCo and ferrite magnets have 1.02-1.09 (Arnold Magnetic Technologies), "
                                  "which this model leaves out. Source of Br: " + MAGNET_GRADES[p["grade"]][1] + ".")),
            Group("probe", "Measure", "probe", ["zmax_mm"],
                  lambda p: f"along the axis, 0 - {p['zmax_mm']:g} mm from the north face",
                  note="The flux density along the magnet's axis is reported in gauss (1 mT = 10 G) at 0, 1, 2, 5, 10, "
                       "20, 50 and 100 mm (as far as this range goes), and drawn as a graph."),
            Group("mesh", "Mesh", "mesh", ["level"], lambda p: self.meta["level"].choice_label(p["level"]).lower(),
                  note="Mesh of the finite-element solver (Magpylib needs none). Normal agrees with the exact field "
                       "within 1 % (tests/bench_magnet.py)."),
        ]

    def _shape_text(self, p):
        if p["shape"] == "block":
            return f"block {p['L_mm']:g} x {p['W_mm']:g} x {p['t_mm']:g} mm"
        if p["shape"] == "ring":
            return f"ring Ø{p['d_mm']:g} / Ø{p['di_mm']:g} x {p['t_mm']:g} mm"
        return f"cylinder Ø{p['d_mm']:g} x {p['t_mm']:g} mm"

    def _mat_text(self, p):
        return f"{p['grade']}, Br {self.br(p):g} T"

    @staticmethod
    def br(p):
        v = MAGNET_GRADES[p["grade"]][0]
        return float(p["Br_T"]) if v is None else float(v)

    def check(self, p):
        out = []
        if p["shape"] == "ring" and not (0 < p["di_mm"] < p["d_mm"]):
            out.append("A ring needs a hole smaller than its outer diameter (and larger than 0).")
        return out

    def solver_list(self):
        return [("Magpylib", "Magpylib: exact analytic field of an ideal (rigidly magnetised) magnet"),
                ("FEM", "3-D finite elements (Gmsh + scikit-fem, magnetic scalar potential) - independent of Magpylib")]

    def job(self, p):
        return {"shape": p["shape"], "d": float(p["d_mm"]), "di": float(p["di_mm"]), "t": float(p["t_mm"]),
                "L": float(p["L_mm"]), "W": float(p["W_mm"]), "Br": self.br(p), "level": int(p["level"])}

    def size(self, p):
        return max(p["L_mm"], p["W_mm"], p["t_mm"]) if p["shape"] == "block" else max(p["d_mm"], p["t_mm"])

    def magpy_magnet(self, p):
        import magpylib as magpy
        Br, t = self.br(p), p["t_mm"]
        if p["shape"] == "block":
            return magpy.magnet.Cuboid(polarization=(0, 0, Br), dimension=(p["L_mm"], p["W_mm"], t))
        if p["shape"] == "ring":
            return magpy.magnet.CylinderSegment(polarization=(0, 0, Br),
                                                dimension=(p["di_mm"] / 2, p["d_mm"] / 2, t, 0, 360))
        return magpy.magnet.Cylinder(polarization=(0, 0, Br), dimension=(p["d_mm"], t))

    def exact_axis(self, p, z):
        """Closed-form on-axis flux density (T) at distances z (mm) from the north face (supermagnete FAQ, Camacho &
        Sosa; a ring = outer cylinder - hole)."""
        Br, t = self.br(p), p["t_mm"]
        z = np.asarray(z, float)
        if p["shape"] == "block":
            L, W = p["L_mm"], p["W_mm"]
            with np.errstate(divide="ignore", invalid="ignore"):
                a = np.where(z > 0, np.arctan(L * W / (2 * z * np.sqrt(4 * z * z + L * L + W * W))), np.pi / 2)
            b = np.arctan(L * W / (2 * (t + z) * np.sqrt(4 * (t + z) ** 2 + L * L + W * W)))
            return Br / np.pi * (a - b)

        def cyl(R):
            return Br / 2 * ((t + z) / np.sqrt(R * R + (t + z) ** 2) - z / np.sqrt(R * R + z * z))
        out = cyl(p["d_mm"] / 2)
        if p["shape"] == "ring":
            out = out - cyl(p["di_mm"] / 2)
        return out

    def distances(self, p):
        return [d for d in self.DIST if d <= p["zmax_mm"] + 1e-9]

    def grid(self, p):
        s = self.size(p)
        ext = 1.6 * s + 0.5 * p["t_mm"]
        n = 121
        return np.linspace(-ext, ext, n), np.linspace(-ext, ext, n)

    def solve(self, p, workdir, disabled, progress):
        import json
        import os
        import subprocess
        import sys
        dist = self.distances(p)
        zs = np.linspace(0.0, p["zmax_mm"], 161)
        gx, gz = self.grid(p)
        res, notes = [], []
        if "Magpylib" not in disabled:
            progress("Magpylib: analytic field ...")
            try:
                mg = self.magpy_magnet(p)
                t2 = p["t_mm"] / 2
                Bax = np.asarray(mg.getB(np.c_[np.zeros_like(zs), np.zeros_like(zs), t2 + zs])).reshape(-1, 3)
                X, Z = np.meshgrid(gx, gz, indexing="ij")
                G = np.asarray(mg.getB(np.c_[X.ravel(), np.zeros(X.size), Z.ravel()])).reshape(len(gx), len(gz), 3)
                Bd = np.asarray(mg.getB(np.c_[np.zeros(len(dist)), np.zeros(len(dist)),
                                              t2 + np.asarray(dist)])).reshape(-1, 3)[:, 2]
                r = {"name": "Magpylib (analytic)", "_axis": (zs, Bax[:, 2]), "_grid": (gx, gz, G),
                     "_lines": self._field_lines(gx, gz, G, p)}
                for d_, b_ in zip(dist, Bd):
                    r[f"B{d_:g}"] = float(b_) * GAUSS
                res.append(r)
            except Exception as e:  # noqa: BLE001
                res.append({"name": "Magpylib (analytic)", "error": f"{type(e).__name__}: {e}"})
        if "FEM" not in disabled:
            progress("3-D finite elements: meshing and solving ...")
            try:
                os.makedirs(workdir, exist_ok=True)
                job = dict(self.job(p), z_axis=sorted(set(list(dist) + list(zs))), grid={"x": gx.tolist(),
                                                                                          "z": gz.tolist()})
                jp, op = os.path.join(workdir, "pm_job.json"), os.path.join(workdir, "pm_out.npz")
                json.dump(job, open(jp, "w", encoding="utf-8"))
                if os.path.exists(op):
                    os.remove(op)
                root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
                flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
                try:
                    from ..core import runctl       # inside a run: Stop ends the solver too
                    pr = runctl.run([sys.executable, "-m", "solverstudio.modules.magnetics.pm_fem", jp, op],
                                    capture_output=True, text=True, cwd=root, creationflags=flags,
                                    timeout=4 * 3600)
                except subprocess.TimeoutExpired:
                    raise RuntimeError("the finite-element solve took longer than 4 hours and was stopped")
                if pr.returncode != 0 or not os.path.exists(op):
                    # the solver's last few lines that say something, traceback lines left out (review 2026-12-24:
                    # output of blank lines only raised IndexError, and a blank stderr hid a stdout with the reason)
                    from . import crash
                    text = f"{pr.stdout or ''}\n{pr.stderr or ''}"
                    said = [ln.strip() for ln in crash.plain(text, limit=len(text) + 1).splitlines() if ln.strip()] \
                        if text.strip() else []
                    raise RuntimeError(" / ".join(said[-3:]) if said else
                                       f"the solver stopped (exit code {pr.returncode}) without a message")
                z = np.load(op)
                za, ba = np.asarray(z["z_axis"]), np.asarray(z["Bz_axis"])
                Gf = (np.asarray(z["grid_x"]), np.asarray(z["grid_z"]), np.asarray(z["grid_B"]))
                r = {"name": f"FEM 3-D ({int(z['cells']):,} elements)", "_axis": (zs, np.interp(zs, za, ba)),
                     "_grid": Gf, "_lines": self._field_lines(*Gf, p)}
                for d_ in dist:
                    r[f"B{d_:g}"] = float(ba[np.argmin(np.abs(za - d_))]) * GAUSS
                res.append(r)
            except Exception as e:  # noqa: BLE001
                res.append({"name": "FEM 3-D", "error": f"{type(e).__name__}: {e}"})
        ok = [r for r in res if "error" not in r]
        if not ok:
            return {"status": "error", "error": "; ".join(r["error"] for r in res)}
        # verdict: every distance where the field is at least 2 % of the face field; 1 % tolerance
        ex = self.exact_axis(p, dist) * GAUSS
        bmax = max(abs(float(x)) for x in ex) or 1.0
        rows, worst = [], 0.0
        for d_, e_ in zip(dist, ex):
            vals = [r.get(f"B{d_:g}") for r in res]
            v = [x for x in vals if x is not None]
            judged = abs(e_) >= 0.02 * bmax
            sp = ((max(v) - min(v)) / max(abs(x) for x in v)) if len(v) >= 2 and max(abs(x) for x in v) > 0 else None
            tol = 0.01 if judged else 0.0
            if sp is not None and tol:
                worst = max(worst, sp / tol)
            rows.append((f"B at {d_:g} mm from the north face [gauss]", vals, sp, tol, float(e_)))
        status = "single" if len(ok) < 2 else ("verified" if worst <= 1 else "disagree")
        out = {"status": status, "res": res, "rows": rows, "names": [r["name"] for r in res],
               "short": ["Magpylib" if r["name"].startswith("Magpylib") else "FEM 3-D" for r in res],
               "detail": f"largest difference / tolerance {worst:.2g}" if len(ok) >= 2 else ""}
        if p["grade"].startswith("AlNiCo"):
            out["notes"] = notes + ["AlNiCo: the rigid model overstates the field of AlNiCo magnets that are short for "
                                    "their size - AlNiCo demagnetises itself along its curved demagnetisation curve "
                                    "(Arnold). Treat these values as an upper limit."]
        return out

    def camera(self):
        return (0.3, -1.0, 0.25), (0.0, 0.0, 1.0)        # facing the field plane (x-z through the axis)

    # ---- 3-D model
    def geometry(self, p, cut=False):
        t = p["t_mm"]
        sh = []
        for k, (z0, col) in enumerate(((t / 4, "#d23a3a"), (-t / 4, "#1f6fd1"))):     # north half red, south blue
            if p["shape"] == "block":
                m = box(-p["L_mm"] / 2, p["L_mm"] / 2, -p["W_mm"] / 2, p["W_mm"] / 2, z0 - t / 4, z0 + t / 4)
            elif p["shape"] == "ring":
                m = ring((0, 0, z0), (0, 0, 1), p["di_mm"] / 2, p["d_mm"] / 2, t / 2)
            else:
                m = cylinder((0, 0, z0), (0, 0, 1), p["d_mm"] / 2, t / 2)
            sh.append(solid(f"pole{k}", m, col))
        s = self.size(p)
        sh.append(arrow((0, 0, -0.35 * t), (0, 0, 1), 0.7 * t, "#ffffff", "magnetisation"))
        zt = t / 2 + p["zmax_mm"]
        sh.append(line_shape("axis", [(0, 0, t / 2), (0, 0, zt)], color="#2b2f36", width=2.0))
        return sh

    def _field_lines(self, gx, gz, G, p, n=16):
        """Field lines from seeds just outside the north and the south face; a line ends where it re-enters the magnet."""
        half = (p["L_mm"] if p["shape"] == "block" else p["d_mm"]) / 2
        inner = p["di_mm"] / 2 if p["shape"] == "ring" else 0.0
        t2 = p["t_mm"] / 2
        xs = np.linspace(-0.92 * half, 0.92 * half, n)
        if inner:
            xs = xs[np.abs(xs) > inner * 1.05]
        seeds = np.r_[np.c_[xs, np.full(len(xs), t2 * 1.04)], np.c_[xs, np.full(len(xs), -t2 * 1.04)]]
        sgn = np.r_[np.ones(len(xs)), -np.ones(len(xs))]
        return trace_lines(gx, gz, G, seeds, sgn,
                           inside=lambda q: (np.abs(q[:, 0]) < half) & (np.abs(q[:, 0]) > inner) & (np.abs(q[:, 1]) < t2))

    def views(self, p, out):
        vs = []
        for r in ok_results(out):
            if "_grid" not in r:
                continue
            gx, gz, G = r["_grid"]
            fmap = field_map_shapes(gx, gz, G, r.get("_lines") or [])
            nm = "Magpylib" if r["name"].startswith("Magpylib") else "FEM"

            def shapes(_k, fmap=fmap):
                return self.geometry(p) + fmap

            def labels(_k, r=r):
                # 1 and 2 mm sit on top of the 0 mm label at this scale: they are in the table and the graph
                d = [x for x in self.distances(p) if x not in (1.0, 2.0)]
                pts = [(0, 0, p["t_mm"] / 2 + x) for x in d]
                return pts, [f"{x:g} mm: {r[f'B{x:g}']:.4g} G" for x in d]
            vs.append(View(f"Field around the magnet ({nm}): |B| in gauss, field lines", shapes, labels=labels))
        return vs or [View("Model", lambda _k: self.geometry(p))]

    def graphs(self, p, out):
        rr = [r for r in ok_results(out) if "_axis" in r]
        zs = np.linspace(0.0, p["zmax_mm"], 400)
        ex = self.exact_axis(p, zs) * GAUSS

        def plot(ax, _k, log=False):
            ax.plot(zs, np.abs(ex) if log else ex, color="black", lw=1, label="closed form (supermagnete / Camacho)")
            for r in rr:
                z_, b_ = r["_axis"]
                y = np.asarray(b_) * GAUSS
                ax.plot(z_, np.abs(y) if log else y, "--" if "FEM" in r["name"] else "-", label=r["name"])
            ax.set_xlabel("distance from the north face along the axis [mm]")
            ax.set_ylabel("|Bz| [gauss]" if log else "Bz [gauss]   (1 mT = 10 G)")
            if log:
                ax.set_yscale("log")
            ax.set_title(f"{p['grade']}, {self._shape_text(p)}")

        def series():
            return [("closed form", (zs, ex), ("z [mm]", "Bz [G]"))] + \
                [(r["name"], (r["_axis"][0], np.asarray(r["_axis"][1]) * GAUSS), ("z [mm]", "Bz [G]")) for r in rr]
        return [Graph("Gauss along the axis", plot, series),
                Graph("Gauss along the axis (log scale)", lambda ax, k: plot(ax, k, log=True), series)]


# ======================================================================= radio through a wall
class RfWallSpec(SystemsSpec):
    key, short, icon, study_name = "rf_wall", "Radio through a wall", "settings", "Wall 1"
    names = {"rf_meep": ("Meep", "Meep FDTD, a 1-D plane wave (needs WSL - no Windows build)"),
             "rf_openems": ("openEMS", "openEMS FDTD, a plane wave in a TEM cell (Windows solver pack, or WSL)"),
             "rf_fdtd": ("Own FDTD", "1-D FDTD written for this app (Yee scheme), in SolverStudio itself - with "
                                     "openEMS the pair that runs without WSL")}

    def __init__(self):
        super().__init__({"freq_GHz": dict(lo=0.1, hi=100.0, dec=3, step=0.1),
                          "thickness_cm": dict(lo=0.05, hi=200.0, dec=2, step=1.0)})
        self.meta["material"].label = "Wall material"
        self.groups = [
            Group("signal", "Signal", "load", ["freq_GHz"],
                  lambda p: f"{p['freq_GHz']:g} GHz radio wave, straight onto the wall",
                  note="A plane wave hits the wall square on (normal incidence)."),
            Group("wall", "Wall", "material", ["material", "thickness_cm"],
                  lambda p: f"{p['material']}, {p['thickness_cm']:g} cm thick", note=self._prop_note),
        ]

    def _prop_note(self, p):
        try:
            eps, sig = D.rf_props(p["material"], p["freq_GHz"] * 1e9)
            a, b, c, d, f_lo, f_hi, src = D.RF_MATERIALS[p["material"]]
            rng = "" if f_lo <= p["freq_GHz"] <= f_hi else (f" Outside the fit's range ({f_lo:g}-{f_hi:g} GHz): "
                                                           "the values are extrapolated.")
            real = (" Real walls vary: a 10 cm concrete slab measured 16 +- 2.5 dB at 3.5 GHz (ITU-R P.2346-6), "
                    "where these generic properties give 10.4 dB." if p["material"] == "Concrete" else "")
            return (f"At {p['freq_GHz']:g} GHz: relative permittivity {eps:.3g}, conductivity {sig:.3g} S/m "
                    f"({src}).{rng}{real}")
        except Exception:  # noqa: BLE001
            return ""

    def camera(self):
        return (0.0, -1.0, 0.15), (0.0, 0.0, 1.0)          # side view: the wave runs to the right through the wall

    def _size(self, p):
        lam = 299.792458 / p["freq_GHz"]                    # mm
        t = p["thickness_cm"] * 10.0
        return lam, t, max(1.2 * lam, 1.5 * t)

    def geometry(self, p, sheet=None):
        lam, t, H = self._size(p)
        sh = [solid("wall", box(0, t, -H, H, -H, H), "#b8ab9a", opacity=0.3 if sheet is not None else 1.0)]
        sh.append(solid("source", cylinder((-lam, 0, 0), (0, 0, 1), lam * 0.03, lam * 0.5), RED, in_bounds=False))
        sh.append(solid("receiver", cylinder((t + lam, 0, 0), (0, 0, 1), lam * 0.03, lam * 0.5), GREEN,
                        in_bounds=False))
        if sheet is None:
            sh.append(arrow((-0.85 * lam, 0, 0), (1, 0, 0), 0.7 * lam, RED, "wave"))
        else:
            sh += sheet
        return sh

    def _field_shapes(self, p, fld, k, amp):
        lam, t, H = self._size(p)
        x = (np.asarray(fld["z"], float) + p["thickness_cm"] / 200.0) * 1000.0     # m, wall centred -> mm, wall 0..t
        e = np.asarray(fld["Ex"][k], float)
        g = pv.RectilinearGrid(x, np.array([0.0]), np.array([-H, H]))
        g.point_data["E"] = np.concatenate([e, e])                                  # a plane wave: the same up the wall
        line = line_shape("wave_line", np.c_[x, np.full(len(x), -1.0), e / amp * 0.45 * H], color=DARK, width=2.5)
        return [field("field", g, "E", (-amp, amp), "Electric field\n(1 = arriving wave)", cmap="coolwarm", cap=None),
                line]

    def views(self, p, out):
        vs = []
        rs = [r for r in ok_results(out) if r.get("_field")]
        if rs:
            r = rs[0]
            fld = r["_field"]
            amp = max(float(np.max(np.abs(np.asarray(fld["Ex"], float)))), 1e-9)
            nm = r["name"].split(" (")[0]
            others = [o for o in ok_results(out) if o is not r and o.get("loss") is not None]
            chk = (f" {others[0]['name'].split(' (')[0]} gives {others[0]['loss']:.2f} dB." if others
                   else " Single solver: not cross-checked.")
            ex = D.rf_exact(p)
            eps, sig = D.rf_props(p["material"], p["freq_GHz"] * 1e9)
            vs.append(View(
                f"Radio wave through the wall - actual ({nm}, slow motion)",
                lambda k: self.geometry(p, self._field_shapes(p, fld, k, amp)), frames=len(fld["Ex"]),
                frame_text=lambda k: f"phase {fld['phase_deg'][k]:.0f} deg of one cycle (one cycle lasts "
                                     f"{1.0 / p['freq_GHz']:.3g} ns); press play to run it slowly",
                labels=lambda _k: ([(p["thickness_cm"] * 5.0, 0.0, 1.05 * self._size(p)[2]),
                                    (-0.6 * self._size(p)[0], 0.0, -0.75 * self._size(p)[2]),
                                    (p["thickness_cm"] * 10.0 + 0.6 * self._size(p)[0], 0.0,
                                     -0.75 * self._size(p)[2])],
                                   [f"{p['material']} wall, {p['thickness_cm']:g} cm", "wave arriving (1)",
                                    f"{r['loss']:.1f} dB weaker"]),
                caption=(f"Computed by {nm}: the radio wave's electric field on a plane through the wall, one cycle "
                         f"in slow motion (1 = the wave as it arrives). It loses {r['loss']:.2f} dB in the wall: "
                         f"{r['T']:.3g} % of the power gets through, {r['R']:.3g} % bounces back (the ripple in "
                         f"front is the reflected wave meeting the arriving one).{chk} Exact (transfer matrix): "
                         f"{ex['loss']:.2f} dB. Wall: relative permittivity {eps:.3g}, conductivity {sig:.3g} S/m "
                         "(ITU-R P.2040). Not modelled: anything but a flat, uniform wall square to the wave (no "
                         "edges, doors, rebar or moisture).")))
        vs.append(View("Model", lambda _k: self.geometry(p)))
        return vs

    def graphs(self, p, out):
        rs = [r for r in ok_results(out) if r.get("_band")]
        eps, sig = D.rf_props(p["material"], p["freq_GHz"] * 1e9)
        d = p["thickness_cm"] / 100.0

        def band(ax, _k):
            f = None
            for r in rs:
                f = np.asarray(r["_band"]["freq"]) / 1e9
                ax.plot(f, -10 * np.log10(np.maximum(np.asarray(r["_band"]["T"]), 1e-30)), lw=1.5,
                        label=r["name"])
            if f is not None:
                fe = np.linspace(f.min(), f.max(), 300)
                te, _re = D.rf_slab(fe * 1e9, eps, sig, d)
                ax.plot(fe, -10 * np.log10(te), "k--", lw=1, label="exact (transfer matrix)")
            ax.set_xlabel("frequency [GHz] (wall properties held at the study frequency)")
            ax.set_ylabel("loss through the wall [dB]")

        def sweep(ax, _k):
            a, b, c, dd, f_lo, f_hi = D.RF_MATERIALS[p["material"]][:6]
            fs = np.linspace(f_lo, f_hi, 400)
            ts = [D.rf_slab(f * 1e9, *D.rf_props(p["material"], f * 1e9), d)[0] for f in fs]
            ax.plot(fs, -10 * np.log10(np.maximum(ts, 1e-30)), color="black", lw=1.2,
                    label=f"exact, {p['thickness_cm']:g} cm {p['material']} (ITU-R P.2040 properties)")
            ax.axvline(p["freq_GHz"], color="#d23a3a", lw=1, label="the study frequency")
            ax.set_xlabel("frequency [GHz]")
            ax.set_ylabel("loss through the wall [dB]")

        def band_series():
            return [(r["name"], (np.asarray(r["_band"]["freq"]), -10 * np.log10(np.maximum(r["_band"]["T"], 1e-30))),
                     ("f [Hz]", "loss [dB]")) for r in rs]
        grs = []
        if rs:
            grs.append(Graph("Loss over the band: both codes and the exact solution", band, band_series))
        def sweep_series():
            fs = np.linspace(*D.RF_MATERIALS[p["material"]][4:6], 400)
            ts = [D.rf_slab(f * 1e9, *D.rf_props(p["material"], f * 1e9), d)[0] for f in fs]
            return [("exact", (fs, -10 * np.log10(np.maximum(ts, 1e-30))), ("f [GHz]", "loss [dB]"))]
        grs.append(Graph("Loss vs frequency (exact, ITU-R P.2040 wall properties)", sweep, sweep_series))
        grs.append(self.bar_graph(out, "loss", "Loss through the wall [dB]"))
        return grs


# ======================================================================= corrosion over the years
class CorrosionSpec(Spec):
    """Atmospheric corrosion by the standards' formula (modules/systems/corrosion.py): no solver, so its verdict is
    'the standard's model', never 'verified'."""
    key, short, icon, study_name = "corrosion", "Corrosion over the years", "warning", "Corrosion 1"
    title = "Atmospheric corrosion over the years (ISO 9223 / ISO 9224)"
    LOOK = {"Carbon steel": "#8d969e", "Zinc (galvanised coating)": "#b9c4cc", "Copper": "#c27a4a",
            "Aluminium": "#d3d8de"}

    def __init__(self):
        from ..modules.systems import corrosion as C
        self.C = C
        self.meta = {
            "metal": Meta("Metal", C.METALS[0], choices=list(C.METALS)),
            "thickness_mm": Meta("Thickness", 5.0, "mm", lo=0.001, hi=1000.0, dec=3, step=0.5),
            "sides": Meta("Sides open to the air", 2, "", lo=1, hi=2, integer=True),
            "category": Meta("Atmosphere (ISO 9223 category)", "C3 medium", choices=list(C.CATEGORIES)),
            "years": Meta("Years", 25.0, "years", lo=0.1, hi=C.MAX_YEARS, dec=1, step=1.0),
        }
        self.groups = [
            Group("metal", "Metal", "material", ["metal", "thickness_mm", "sides"],
                  lambda p: f"{p['metal']}, {p['thickness_mm']:g} mm, {int(p['sides'])} side(s) open to the air",
                  note="A zinc coating: enter its thickness (for example 0.085 mm for 85 µm of hot-dip zinc)."),
            Group("air", "Atmosphere", "warning", ["category"], lambda p: f"ISO 9223 category {p['category']}",
                  note="C1 heated indoors ... C3 urban or mildly coastal ... C5 industrial or coastal ... CX extreme "
                       "marine (ISO 9223 Table 1 names; Annex C describes them)."),
            Group("time", "Time", "graph", ["years"], lambda p: f"{p['years']:g} years"),
        ]

    def solver_list(self):
        return [("ISO 9224", "the standard's thinning law with ISO 9223 first-year rates (a formula, no solver)")]

    def geometry(self, p, k_years=None):
        """A 40 x 40 mm piece at true thickness; with k_years, what is left after that many years (the category's
        highest rate, its lowest where the standard has no highest) and the as-new outline."""
        t = p["thickness_mm"]
        col = self.LOOK.get(p["metal"], STEEL)
        if k_years is None:
            return [solid("plate", box(-20, 20, -20, 20, 0, t), col)]
        lo, hi = self.C.first_year_rate(p["metal"], p["category"])
        r = hi if hi is not None else lo
        d = min(self.C.depth(r, k_years, self.C.EXPONENTS[p["metal"]][1]) / 1000.0, t / p["sides"])
        z0, z1 = (d, t - d) if p["sides"] == 2 else (0.0, t - d)
        sh = []
        if z1 > z0 + 1e-9:
            sh.append(solid("plate", box(-20, 20, -20, 20, z0, z1), col))
        edges = box(-20, 20, -20, 20, 0, t).extract_feature_edges(30)
        sh.append({"name": "as_new", "mesh": edges, "style": dict(color="#3c4450", line_width=1.5), "cap": None,
                   "in_bounds": True})
        return sh

    def solve(self, p, workdir, disabled, progress):
        C = self.C
        lo, hi = C.first_year_rate(p["metal"], p["category"])
        b1, b2 = C.EXPONENTS[p["metal"]]
        t = p["years"]
        per_side = p["thickness_mm"] * 1000.0 / p["sides"]          # micrometres each open side can lose

        def row(label, f):
            return (label, [f(lo), (f(hi) if hi is not None else None)], None, None, None)
        rows = [row("First-year corrosion rate (ISO 9223) [µm/year]", lambda r: r),
                row(f"Depth after {t:g} years, average exponent B1 = {b1} [µm]", lambda r: C.depth(r, t, b1)),
                row(f"Depth after {t:g} years, upper exponent B2 = {b2} [µm]", lambda r: C.depth(r, t, b2)),
                row(f"Depth after {t:g} years if it never slows down [µm]", lambda r: C.steady_depth(r, t, b2)),
                row("Thickness left, upper exponent [mm]",
                    lambda r: max(p["thickness_mm"] - p["sides"] * C.depth(r, t, b2) / 1000.0, 0.0)),
                row("Thickness left if it never slows down [mm]",
                    lambda r: max(p["thickness_mm"] - p["sides"] * C.steady_depth(r, t, b2) / 1000.0, 0.0))]
        if p["metal"] != "Aluminium":                # its pits go through long before (ISO 9224, 6.4)
            rows += [row("Years until it is eaten through, upper exponent", lambda r: C.years_to(r, per_side, b2)),
                     row("Years until it is eaten through if it never slows down",
                         lambda r: C.steady_years(r, per_side, b2))]
        return {"status": "standard", "res": [], "rows": rows, "notes": C.notes(p["metal"], p["category"], t),
                "headline": "STANDARD'S MODEL: ISO 9223 first-year rates and the ISO 9224 thinning law - a formula "
                            "from the standards, not a simulation.",
                "names": ["lower rate of the category", "upper rate of the category"],
                "short": ["Category's lowest rate", "Category's highest rate"], "detail": C.SOURCE}

    def views(self, p, out):
        C = self.C
        lo, hi = C.first_year_rate(p["metal"], p["category"])
        r = hi if hi is not None else lo
        b2 = C.EXPONENTS[p["metal"]][1]
        n = 40
        yrs = [p["years"] * k / (n - 1) for k in range(n)]
        d_end = C.depth(r, p["years"], b2)
        left = max(p["thickness_mm"] - p["sides"] * d_end / 1000.0, 0.0)
        cap = (f"ISO 9224's law with the category's {'highest' if hi is not None else 'lowest'} first-year rate "
               f"{r:.3g} µm/year and the upper exponent B2 = {b2}: after {p['years']:g} years {d_end:.0f} µm off each "
               f"open side, {left:.3g} mm of {p['thickness_mm']:g} mm left (true scale; the dark outline is the part "
               "when new). "
               + ("" if hi is not None else "The standard gives no highest rate here: the real loss is larger. ")
               + "Uniform loss only - pits, crevices, galvanic contact and coating breakdown are not in this model.")
        # (until 2026-12-25 the title said "upper estimate", also over aluminium in CX, drawn with the lowest rate)
        which = "highest rate of the category" if hi is not None else "lowest rate: the real loss is larger"
        return [View(f"The part over the years - actual (ISO 9224, {which})",
                     lambda k: self.geometry(p, yrs[k]), frames=n,
                     frame_text=lambda k: (f"after {yrs[k]:.3g} years: "
                                           f"{C.depth(r, yrs[k], b2):.0f} µm off each open side"),
                     caption=cap),
                View("Model", lambda _k: self.geometry(p))]

    def graphs(self, p, out):
        C = self.C
        lo, hi = C.first_year_rate(p["metal"], p["category"])
        b1, b2 = C.EXPONENTS[p["metal"]]
        ts = np.linspace(0.0, max(p["years"], 1.0) * 1.2, 300)

        def curves():
            out_ = []
            for r, rn in ((lo, "lowest"), (hi, "highest")):
                if r is None:
                    continue
                for b, bn in ((b1, "B1 average"), (b2, "B2 upper")):
                    out_.append((f"{rn} rate {r:.3g} µm/a, {bn}", ts, np.array([C.depth(r, t, b) for t in ts])))
            r = hi if hi is not None else lo
            out_.append((f"{'highest' if hi is not None else 'lowest'} rate, never slows down", ts,
                         np.array([C.steady_depth(r, t, b2) for t in ts])))
            return out_

        def plot(ax, _k):
            for lab, x, y in curves():
                ax.plot(x, y, lw=1.4, label=lab)
            if p["metal"] != "Aluminium":
                ax.axhline(p["thickness_mm"] * 1000.0 / p["sides"], color="black", lw=0.8, ls="--",
                           label="eaten through (each open side)")
            ax.axvline(p["years"], color="#d23a3a", lw=1, label="the study's years")
            ax.set_xlabel("years")
            ax.set_ylabel("corrosion depth [µm]")
        return [Graph("Corrosion depth over the years (ISO 9224)", plot,
                      lambda: [(lab, (x, y), ("years", "depth [um]")) for lab, x, y in curves()])]


SPECS = {"rotor": RotorSpec, "combustion": CombustionSpec, "battery": BatterySpec, "multibody": PendulumSpec,
         "optimise": OptimiseSpec, "antenna": AntennaSpec, "radiation": RadiationSpec, "magnetics": MagneticsSpec,
         "optics": OpticsSpec, "sph": SphSpec, "magnet": MagnetSpec, "rf_wall": RfWallSpec,
         "corrosion": CorrosionSpec}


def spec(key):
    return SPECS[key]()


def _electronics():
    """Electronics cooling (close-out C8): its spec lives in electronics_spec.py (imported when first used)."""
    from .electronics_spec import ElectronicsSpec
    return ElectronicsSpec()


SPECS["electronics"] = _electronics


def _flutter():
    """Flutter - transient fluid-structure interaction (close-out B14): its spec lives in flutter_ws.py."""
    from .flutter_ws import FlutterSpec
    return FlutterSpec()


SPECS["flutter"] = _flutter
