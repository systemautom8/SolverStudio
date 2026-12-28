"""An electronics-cooling model from its values: a board (layer stack), components on its top face (each a heat
source: a block of its own material, or the two-resistor compact model), an optional finned heat sink on one
component with a thermal interface pad, and the cooling. Builds the boxes, the grid, every cell's conductivity and
heat source, the cooled faces with their correlation data, and the compact-model network (solve.py).

Coordinates (mm): the board spans x 0..L, y 0..W, z -t..0 (its top face at z = 0); components stand on it.
"""
from __future__ import annotations

import copy
import math

import numpy as np

from . import closed, radiate
from .grid import SIDE_NAMES, Grid, Box

# body ids: board (or its layers) 100+, components 200+, interface pad 300, heat sink 400, air 900 (conjugate)
BOARD, COMP, TIM, SINK, AIR = 100, 200, 300, 400, 900

DEFAULT_LAYERS = [
    {"kind": "copper", "t_um": 35.0, "coverage": 30.0},
    {"kind": "dielectric", "t_um": 200.0},
    {"kind": "copper", "t_um": 35.0, "coverage": 90.0},
    {"kind": "dielectric", "t_um": 1060.0},
    {"kind": "copper", "t_um": 35.0, "coverage": 90.0},
    {"kind": "dielectric", "t_um": 200.0},
    {"kind": "copper", "t_um": 35.0, "coverage": 30.0},
]

DEFAULT_COMPS = [
    {"name": "U1", "x": 40.0, "y": 40.0, "L": 15.0, "W": 15.0, "H": 1.2, "P": 3.0, "model": "2R", "Rjc": 1.5,
     "Rjb": 6.0, "k": 0.9, "eps": 0.9, "vias": 16, "via_d": 0.3, "via_t": 25.0},
    {"name": "U2", "x": 82.0, "y": 20.0, "L": 6.0, "W": 5.0, "H": 1.0, "P": 0.6, "model": "block", "Rjc": 0.0,
     "Rjb": 0.0, "k": 0.9, "eps": 0.9, "vias": 0, "via_d": 0.3, "via_t": 25.0},
]

DEFAULTS = {
    # board_model "layers" (until 2026-12-25 "orthotropic", one body with the stack's averaged conductivity): the average
    # holds for heat that is already spread; under a small package it is 41 % too hot (2 mm, this stack) or, with
    # separate tracks (0 %) on the outer layers, 60 to 10 % too cool (1 to 5 mm) against the exact layered solution
    "board_L": 100.0, "board_W": 80.0, "board_model": "layers", "k_cu": 391.0, "k_d_xy": 0.4, "k_d_z": 0.4,
    "board_eps": 0.9,
    "cooling": "natural", "orientation": "horizontal", "Ta": 25.0, "U": 1.0, "radiation": 1, "h_fixed": 10.0,
    "edge_hold": 0, "edge_T": 40.0,
    "sink_on": "U1", "sink_L": 30.0, "sink_W": 30.0, "sink_t": 2.0, "fins": 7, "fin_dir": "x", "fin_t": 1.0,
    "fin_h": 15.0, "sink_k": 201.0, "sink_eps": 0.85, "tim_t": 100.0, "tim_k": 5.2,
    # board_cells 6 (was 2 until 2026-12-14): the one-body board's least cells through its thickness - with 2 even ones a
    # small package's rise came out 5.8 % low (its board 7.6 %) on the default study, with 6 0.8 % (1.2 %), against 16
    # (research_electronics_thermal.md section 16); since 2026-12-25 they are thinner towards the packages (grid_lines)
    "mesh_h": 2.0, "mesh_hz": 1.0, "board_cells": 6, "comp_cells": 4,
}


def defaults():
    d = dict(DEFAULTS)
    d["layers"] = copy.deepcopy(DEFAULT_LAYERS)
    d["comps"] = copy.deepcopy(DEFAULT_COMPS)
    return d


def comp_index(p, name):
    for i, c in enumerate(p["comps"]):
        if str(c["name"]) == str(name):
            return i
    return None


def board_k(p):
    """(k_inplane, k_through, thickness mm, per-layer) of the board's stack."""
    return closed.stack(p["layers"], float(p["k_cu"]), (float(p["k_d_xy"]), float(p["k_d_z"])))


def fins_along_y(p):
    return str(p.get("fin_dir", "x")) == "y"


def fin_gap(p):
    """Clear distance between two fins (mm); None with fewer than two."""
    n = int(p["fins"])
    if n < 2 or float(p["fin_h"]) <= 0:
        return None
    return (float(p["sink_L"] if fins_along_y(p) else p["sink_W"]) - n * float(p["fin_t"])) / (n - 1)


def sink_boxes(p):
    """The heat sink as boxes (base, fins) centred over its component, and the bottom z of the base; [] if none."""
    i = comp_index(p, p.get("sink_on", "none"))
    if i is None:
        return [], None
    c = p["comps"][i]
    z0 = float(c["H"]) + (0.0 if c["model"] == "2R" else float(p["tim_t"]) * 1e-3)
    x0, y0 = float(c["x"]) - float(p["sink_L"]) / 2, float(c["y"]) - float(p["sink_W"]) / 2
    L, W, tb = float(p["sink_L"]), float(p["sink_W"]), float(p["sink_t"])
    out = [Box(SINK, (x0, y0, z0), (x0 + L, y0 + W, z0 + tb), "heat sink base")]
    n, ft, fh = int(p["fins"]), float(p["fin_t"]), float(p["fin_h"])
    if n > 0 and fh > 0:
        a, w = (x0, L) if fins_along_y(p) else (y0, W)                  # the fins stand side by side along this axis
        for j, s in enumerate([a + w / 2 - ft / 2] if n == 1 else list(np.linspace(a, a + w - ft, n))):
            lo, hi = ((s, y0), (s + ft, y0 + W)) if fins_along_y(p) else ((x0, s), (x0 + L, s + ft))
            out.append(Box(SINK, (*lo, z0 + tb), (*hi, z0 + tb + fh), f"fin {j + 1}"))
    return out, z0


STILL_GAP = 10.0        # mm: in a horizontal air gap up to about this height no flow starts (Ra = 1708 at 9 mm and 30 K)


def still_space(p):
    """The low space between the board and a heat sink that overhangs its package, (x0, x1, y0, y1, height) in mm, or
    None. Its air stands still: it carries heat from face to face (conduction), not away. Until 2026-12-25 both faces
    were cooled like free plates (tests/bench_electronics_ref.py R9)."""
    sb, z0 = sink_boxes(p)
    if not sb or z0 > STILL_GAP:
        return None
    lo, hi = np.maximum(sb[0].lo[:2], 0.0), np.minimum(sb[0].hi[:2], [float(p["board_L"]), float(p["board_W"])])
    return (lo[0], hi[0], lo[1], hi[1], z0) if np.all(hi > lo) else None


ONE_BODY = {}


def one_body_error(p):
    """What the board as one body (averaged conductivity) does to the rise under every component that gives off heat:
    [(name, error)], -0.1 = 10 % too cool, against the same board in layers - the exact solution for both (closed.
    spreading_layers), with about the film coefficients the board will have. Vias carry heat to the inner copper only
    under their package: the lower of the errors without and with them (taken over the whole board) counts."""
    a, b = float(p["board_L"]) * 1e-3, float(p["board_W"]) * 1e-3
    kin, kth, t, per = board_k(p)
    h = 5.0 * float(p["board_eps"]) if int(p["radiation"]) else 0.0
    mode = p.get("cooling")
    h += float(p["h_fixed"]) if mode == "fixed" else \
        closed.h_forced(float(p["U"]), 45.0, 25.0, a * 1e3) if mode == "forced" else 5.0
    out = []
    for c in p["comps"]:
        if float(c["P"]) <= 0:
            continue
        phi = closed.via_fraction(int(c.get("vias", 0)), float(c["via_d"]), float(c["via_t"]),
                                  float(c["L"]) * float(c["W"]))
        key = (a, b, h, phi, tuple(per), *(float(c[k]) for k in ("x", "y", "L", "W")))
        if key not in ONE_BODY:
            if len(ONE_BODY) > 500:
                ONE_BODY.clear()
            src = [float(c[k]) * 1e-3 for k in ("L", "W")]
            at = dict(xc=float(c["x"]) * 1e-3, yc=float(c["y"]) * 1e-3,
                      terms=int(min(max(12 * a / src[0], 12 * b / src[1], 60), 400)))
            e = []
            for f in {0.0, phi}:
                v = lambda k: closed.via_kz(k, float(p["k_cu"]), f)  # noqa: E731
                r = [closed.spreading_layers(a, b, *src, q, h, h, **at)["R_mean"] for q in
                     ([(t * 1e-3, kin, v(kth))], [(x * 1e-3, kxy, v(kz)) for x, kxy, kz in per])]
                e.append(r[0] / r[1] - 1.0)
            ONE_BODY[key] = min(e)
        out.append((str(c["name"]), ONE_BODY[key]))
    return out


def check(p):
    """Plain-language problems with the values ([] = fine)."""
    out = []
    Lb, Wb = float(p["board_L"]), float(p["board_W"])
    try:
        _, _, tb, _ = board_k(p)
    except (ValueError, KeyError, TypeError) as e:
        return [f"Board layers: {e}"]
    if not p["layers"]:
        out.append("The board needs at least one layer.")
    for L in p["layers"]:
        if not 0 < float(L.get("t_um", 0)) < 1e6:              # (false for nan, too)
            out.append("Every board layer needs a thickness above 0.")
        if L.get("kind") == "copper" and not 0 <= float(L.get("coverage", 100)) <= 100:
            out.append("A copper layer's coverage is 0 to 100 %.")
    names = [str(c["name"]) for c in p["comps"]]
    if len(set(names)) != len(names):
        out.append("Two components have the same name.")
    rects = []
    for c in p["comps"]:
        x0, x1 = float(c["x"]) - float(c["L"]) / 2, float(c["x"]) + float(c["L"]) / 2
        y0, y1 = float(c["y"]) - float(c["W"]) / 2, float(c["y"]) + float(c["W"]) / 2
        if min(float(c["L"]), float(c["W"]), float(c["H"])) <= 0:
            out.append(f"{c['name']}: length, width and height must be above 0.")
            continue
        if x0 < -1e-9 or y0 < -1e-9 or x1 > Lb + 1e-9 or y1 > Wb + 1e-9:
            out.append(f"{c['name']} does not lie on the board (its footprint goes past the board's edge).")
        if float(c["P"]) < 0:
            out.append(f"{c['name']}: the power cannot be negative.")
        if c["model"] == "2R" and (float(c["Rjc"]) <= 0 or float(c["Rjb"]) <= 0):
            out.append(f"{c['name']}: the two-resistor model needs junction-to-case and junction-to-board "
                       f"resistances above 0 (from the datasheet).")
        if c["model"] == "block" and float(c["k"]) <= 0:
            out.append(f"{c['name']}: the package conductivity must be above 0.")
        if int(c.get("vias", 0)) > 0:
            phi = closed.via_fraction(int(c["vias"]), float(c["via_d"]), float(c["via_t"]),
                                      float(c["L"]) * float(c["W"]))
            if float(c["via_t"]) * 1e-3 >= float(c["via_d"]) / 2:
                out.append(f"{c['name']}: the via plating is thicker than the via's radius.")
            elif phi >= 0.6:
                out.append(f"{c['name']}: {int(c['vias'])} vias of Ø{float(c['via_d']):g} mm cover "
                           f"{100 * phi:.0f} % of the footprint - more than the footprint can hold.")
        for (a0, a1, b0, b1, nm) in rects:
            if x0 < a1 - 1e-9 and a0 < x1 - 1e-9 and y0 < b1 - 1e-9 and b0 < y1 - 1e-9:
                out.append(f"{c['name']} overlaps {nm}.")
        rects.append((x0, x1, y0, y1, c["name"]))
    if p.get("sink_on", "none") not in ("none", "", None):
        i = comp_index(p, p["sink_on"])
        if i is None:
            out.append(f"The heat sink sits on '{p['sink_on']}', which is not a component.")
        else:
            c = p["comps"][i]
            sx0, sx1 = float(c["x"]) - float(p["sink_L"]) / 2, float(c["x"]) + float(p["sink_L"]) / 2
            sy0, sy1 = float(c["y"]) - float(p["sink_W"]) / 2, float(c["y"]) + float(p["sink_W"]) / 2
            if float(p["sink_L"]) < float(c["L"]) or float(p["sink_W"]) < float(c["W"]):
                out.append("The heat sink's base must be at least as large as its component.")
            if float(p["sink_t"]) <= 0:
                out.append("The heat sink's base needs a thickness above 0.")
            if int(p["fins"]) > 0 and (float(p["fin_t"]) <= 0 or int(p["fins"]) * float(p["fin_t"]) >
                                       float(p["sink_L"] if fins_along_y(p) else p["sink_W"])):
                out.append(f"The fins do not fit on the base (fin count x thickness is more than the base "
                           f"{'length' if fins_along_y(p) else 'width'}).")
            if fins_along_y(p) and p["cooling"] == "forced" and int(p["fins"]) > 1:
                out.append("The air flows along x, but the fins run along y and would stand across it: choose fins "
                           "along x.")
            if float(p["tim_t"]) <= 0 or float(p["tim_k"]) <= 0:
                out.append("The interface pad needs a thickness and a conductivity above 0.")
            z0 = float(c["H"]) + (0.0 if c["model"] == "2R" else float(p["tim_t"]) * 1e-3)
            for o in p["comps"]:
                if o is c:
                    continue
                ox0, ox1 = float(o["x"]) - float(o["L"]) / 2, float(o["x"]) + float(o["L"]) / 2
                oy0, oy1 = float(o["y"]) - float(o["W"]) / 2, float(o["y"]) + float(o["W"]) / 2
                if ox0 < sx1 and sx0 < ox1 and oy0 < sy1 and sy0 < oy1 and float(o["H"]) > z0 - 1e-9:
                    out.append(f"The heat sink over {c['name']} hits {o['name']}.")
    if p["cooling"] == "forced" and float(p["U"]) <= 0:
        out.append("Forced convection needs an air speed above 0.")
    if p["cooling"] == "fixed" and float(p["h_fixed"]) <= 0:
        out.append("The film coefficient must be above 0.")
    total = sum(float(c["P"]) for c in p["comps"])
    if total <= 0:
        out.append("No component gives off heat (every power is 0).")
    if float(p["mesh_h"]) <= 0 or float(p["mesh_hz"]) <= 0:
        out.append("The cell sizes must be above 0.")
    if not out and p["board_model"] != "layers":
        for name, e in one_body_error(p):
            if e < -0.05:                               # too cool: a part could pass a limit that it breaks
                out.append(f"{name}: with the board as one body the board under it comes out about {-100 * e:.0f} % too "
                           f"cool (this layer stack, a part this small). " +
                           ("Conjugate cooling has no other board: use natural or forced convection with 'every layer "
                            "meshed'." if p["cooling"] == "conjugate" else
                            "Set Board in the mesh to 'every layer meshed'."))
    from .cht import check_study
    return out + check_study(p)


def _gravity(p):
    """(axis, sign) of gravity: a horizontal board lies in x-y (gravity -z); a vertical one stands with +y up."""
    return (2, -1) if p.get("orientation", "horizontal") == "horizontal" else (1, -1)


def _facing(side, g):
    ax, sg = side // 2, (1 if side % 2 else -1)
    if ax == g[0]:
        return "up" if sg == -g[1] else "down"
    return "vertical"


def boxes(p):
    """Every box of the model (for the grid and the 3-D view): [(Box, role, name)]."""
    out = []
    Lb, Wb = float(p["board_L"]), float(p["board_W"])
    _, _, tb, per = board_k(p)
    if p["board_model"] == "layers":
        z = 0.0
        for i, (t, _, _) in enumerate(per):
            out.append((Box(BOARD + i, (0, 0, z - t), (Lb, Wb, z), f"board layer {i + 1}"), "board", f"layer {i + 1}"))
            z -= t
    else:
        out.append((Box(BOARD, (0, 0, -tb), (Lb, Wb, 0), "board"), "board", "board"))
    for i, c in enumerate(p["comps"]):
        if c["model"] == "block":
            lo = (float(c["x"]) - float(c["L"]) / 2, float(c["y"]) - float(c["W"]) / 2, 0.0)
            hi = (float(c["x"]) + float(c["L"]) / 2, float(c["y"]) + float(c["W"]) / 2, float(c["H"]))
            out.append((Box(COMP + i, lo, hi, str(c["name"])), "components", str(c["name"])))
    sb, z0 = sink_boxes(p)
    if sb:
        i = comp_index(p, p["sink_on"])
        c = p["comps"][i]
        if c["model"] == "block":
            lo = (float(c["x"]) - float(c["L"]) / 2, float(c["y"]) - float(c["W"]) / 2, float(c["H"]))
            hi = (float(c["x"]) + float(c["L"]) / 2, float(c["y"]) + float(c["W"]) / 2, z0)
            out.append((Box(TIM, lo, hi, "interface pad"), "sink", "interface pad"))
        out += [(b, "sink", b.name) for b in sb]
    return out


def body_info(p):
    """body id -> (role, name, k diag W/(m K), eps)."""
    kin, kth, _, per = board_k(p)
    info = {}
    if p["board_model"] == "layers":
        for i, (_, kxy, kz) in enumerate(per):
            info[BOARD + i] = ("board", f"board layer {i + 1}", (kxy, kxy, kz), float(p["board_eps"]))
    else:
        info[BOARD] = ("board", "board", (kin, kin, kth), float(p["board_eps"]))
    for i, c in enumerate(p["comps"]):
        info[COMP + i] = ("components", str(c["name"]), (float(c["k"]),) * 3, float(c["eps"]))
    info[TIM] = ("sink", "interface pad", (float(p["tim_k"]),) * 3, float(p["sink_eps"]))
    info[SINK] = ("sink", "heat sink", (float(p["sink_k"]),) * 3, float(p["sink_eps"]))
    return info


# The cells beside a package that gives off heat (mm): this share of the length over which heat runs along the board's
# upper layers, at most this share of the package, and growing by EDGE_GROWTH per mm of distance. Until 2026-12-25 they
# were as large as everywhere else: under a 3 x 3 mm package the board came out 6 to 15 % too cool on four kinds of
# board, and the three solvers agreed on it (tests/bench_electronics_ref.py R1)
EDGE_LENGTH, EDGE_SIZE, EDGE_GROWTH = 0.4, 1.0 / 12.0, 0.5
MAX_CELLS = 120000          # board cells: beyond this many the cells beside the packages are made larger again


def _upper_length(p):
    """How far heat runs along the board's upper layers before the first copper below takes it over (mm): these layers
    as a fin, sqrt(sum of kxy t x sum of t / kz)."""
    kin, kth, tb, per = board_k(p)
    C = R = 0.0
    for i, (t, kxy, kz) in enumerate(per if p["board_model"] == "layers" else [(tb, kin, kth)]):
        if i and kxy > 5.0 * float(p["k_d_xy"]):
            break
        C, R = C + kxy * t, R + t / kz
    return math.sqrt(C * R)


def _lines(stops, edges, spans, growth, h):
    """Grid lines (mm) through all stops. Cells of size w at the edges (x, w), growing with the distance up to h, and at
    most c within the spans (lo, hi, c): lines at equal steps of the integral of 1 / size."""
    s, out = np.unique(np.round(np.asarray(stops, float), 9)), []
    for a, b in zip(s[:-1], s[1:]):
        x = a + (b - a) * 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 201)))         # (fine at both ends)
        m = 0.5 * (x[1:] + x[:-1])
        size = np.full(len(m), h)
        for e, w in edges:
            size = np.minimum(size, w + growth * np.abs(m - e))
        for lo, hi, c in spans:
            size = np.where((m > lo) & (m < hi), np.minimum(size, c), size)
        i = np.r_[0.0, np.cumsum(np.diff(x) / size)]
        n = max(int(math.ceil(i[-1] - 1e-6)), 1)
        out += [a, *np.interp(np.arange(1, n) * i[-1] / n, i, x)]
    return out + [s[-1]]


def _board_lines(p, w, growth):
    """Grid lines through the board's thickness (mm): one cell in a copper layer; in the rest cells as deep as they are
    wide beside the packages (w, None = no such package), growing downwards - in one body measured in the depth
    stretched by sqrt(kxy / kz), where conduction is the same in all directions."""
    kin, kth, tb, per = board_k(p)
    one = p["board_model"] != "layers"
    z, deep, out = 0.0, 0.0, []
    for t, kxy, kz in [(tb, kin, kth)] if one else per:
        n, r, y = max(int(p["board_cells"]), 1) if one else 1, math.sqrt(kxy / kz), None
        if one or kxy <= 5.0 * float(p["k_d_xy"]):
            y = np.linspace(0.0, t, 201)
            size = np.full(200, float(p["mesh_hz"]))
            if w is not None:
                size = np.minimum(size, (w + growth * (deep + r * 0.5 * (y[1:] + y[:-1]))) / r)
            i = np.r_[0.0, np.cumsum(np.diff(y) / size)]
            n = max(int(math.ceil(i[-1] - 1e-6)), n)
            out += [-(z + v) for v in np.interp(np.arange(1, n) * i[-1] / n, i, y)]
            deep += r * t
        z += t
    return out


def grid_lines(p):
    """([x], [y], [z] lines (mm) of the board, how many times larger than wanted the cells beside the packages are)."""
    h, nc, H = float(p["mesh_h"]), max(int(p["comp_cells"]), 1), _upper_length(p)
    bx = [b for b, _, _ in boxes(p)]
    fine = min(h / 2.0, 1.0)                                # a finer grid is finer beside the packages too
    hot = [c for c in p["comps"] if float(c["P"]) > 0]
    want = [min(EDGE_LENGTH * H, EDGE_SIZE * min(float(c["L"]), float(c["W"]))) for c in hot]
    for coarse in (1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 16.0, None):
        k = fine * (coarse or 1.0)
        ax = []
        for i in (0, 1):
            fp = [_footprint(c)[i] for c in p["comps"]]
            edges = [] if coarse is None else [(e, k * w) for c, w in zip(hot, want) for e in _footprint(c)[i]]
            stops = [v for b in bx for v in (b.lo[i], b.hi[i])] + [v for f in fp for v in f]
            ax.append(_lines(stops, edges, [(lo, hi, (hi - lo) / nc) for lo, hi in fp], k * EDGE_GROWTH, h))
        ax.append(_board_lines(p, k * min(want) if want and coarse else None, k * EDGE_GROWTH))
        if len(ax[0]) * len(ax[1]) * (len(ax[2]) + len(p["layers"])) <= MAX_CELLS:
            break
    return *ax, coarse or 99.0


def make_grid(p):
    bx = [b for b, _, _ in boxes(p)]
    nc, over = max(int(p["comp_cells"]), 1), 1.0 + 1e-6     # (the lines already keep to the sizes asked for)
    nmin = {COMP + i: (nc, nc, 2) for i in range(len(p["comps"]))}
    nmin[SINK] = (1, nc, 1) if fins_along_y(p) else (nc, 1, 1)
    # the 2R footprints are no boxes: their edges are grid lines all the same (the board's faces under them)
    x, y, z, _ = grid_lines(p)
    return Grid(bx, h=(float(p["mesh_h"]) * over, float(p["mesh_h"]) * over, float(p["mesh_hz"]) * over), nmin=nmin,
                extra=[x, y, z + [float(c["H"]) for c in p["comps"]]])


def _footprint(c):
    return ((float(c["x"]) - float(c["L"]) / 2, float(c["x"]) + float(c["L"]) / 2),
            (float(c["y"]) - float(c["W"]) / 2, float(c["y"]) + float(c["W"]) / 2))


def board_top_bodies(p):
    return [BOARD] if p["board_model"] != "layers" else [BOARD]


def _rects(g, cells, side):
    """Faces on one side and plane as few rectangles: (m, 4) u0 u1 v0 v1 (mm) in the other two axes."""
    o = [a for a in range(3) if a != side // 2]
    X, Y = (g.x, g.y, g.z)[o[0]], (g.x, g.y, g.z)[o[1]]
    i, j = g.ijk[cells, o[0]], g.ijk[cells, o[1]]
    out, live = [], {}
    for u in range(int(i.min()), int(i.max()) + 2):
        v, runs = np.sort(j[i == u]), set()
        if len(v):
            cut = np.nonzero(np.diff(v) > 1)[0]
            runs = set(zip(v[np.r_[0, cut + 1]].tolist(), (v[np.r_[cut, len(v) - 1]] + 1).tolist()))
        for r in [r for r in live if r not in runs]:
            out.append((X[live.pop(r)], X[u], Y[r[0]], Y[r[1]]))
        for r in runs:
            live.setdefault(r, u)
    return np.array(out, float)


def _split(r, zone):
    """Rectangle r = (x0, x1, y0, y1) inside and outside the still space: ([rectangles], [rectangles])."""
    if zone is None:
        return [], [r]
    x0, x1, y0, y1 = max(r[0], zone[0]), min(r[1], zone[1]), max(r[2], zone[2]), min(r[3], zone[3])
    if x1 - x0 < 1e-6 or y1 - y0 < 1e-6:
        return [], [r]
    rest = [(r[0], x0, r[2], r[3]), (x1, r[1], r[2], r[3]), (x0, x1, r[2], y0), (x0, x1, y1, r[3])]
    return [(x0, x1, y0, y1)], [q for q in rest if q[1] - q[0] > 1e-6 and q[3] - q[2] > 1e-6]


_VIEW = {}          # the view factors of the last model (every solver of a run builds the same one)


def _radiation(p, g, air, tops):
    """Exchange areas (mm^2) between the cooled faces - the groups, then the packages' tops - and to the room
    (radiate.py). Every part stands in the way, a two-resistor package too: its sides take up nothing and pass on what
    they get."""
    faces = [{"axis": int(a["sides"][0]) // 2, "sign": 1 if int(a["sides"][0]) % 2 else -1, "plane": a["plane"],
              "rects": _rects(g, a["cells"], int(a["sides"][0]))} for a in air]
    faces += [{"axis": 2, "sign": 1, "plane": t["plane"], "rects": np.array(t["rects"], float)} for t in tops]
    eps, n = [a["eps"] for a in air] + [t["eps"] for t in tops], len(faces)
    bx = [(b.lo, b.hi) for b, role, _ in boxes(p) if role != "board"]
    bx.append(((0.0, 0.0, -board_k(p)[2]), (float(p["board_L"]), float(p["board_W"]), 0.0)))
    for i, c in enumerate(p["comps"]):
        if c["model"] == "2R":
            # (with the pad on it, when it carries the heat sink)
            ((x0, x1), (y0, y1)), H = _footprint(c), float(c["H"])
            H = sink_boxes(p)[1] if comp_index(p, p.get("sink_on", "none")) == i else H
            bx.append(((x0, y0, 0.0), (x1, y1, H)))
            faces += [{"axis": ax, "sign": sg, "plane": pl, "rects": np.array([[u0, u1, 0.0, H]])}
                      for ax, sg, pl, u0, u1 in ((0, -1, x0, y0, y1), (0, 1, x1, y0, y1), (1, -1, y0, x0, x1),
                                                 (1, 1, y1, x0, x1))]
            eps += [0.0] * 4
    key = (tuple((f["axis"], f["sign"], f["plane"], f["rects"].tobytes()) for f in faces),
           tuple(np.asarray(b, float).tobytes() for b in bx))
    if _VIEW.get("key") != key:
        F, A = radiate.view_factors(faces, bx)
        _VIEW.update(key=key, F=F, A=A)
    G, room = radiate.exchange(_VIEW["F"], _VIEW["A"], eps)
    return {"G": G[:n, :n], "room": room[:n]}


def build(p, grid=None):
    """The problem dict for solve.run (see there), plus what the outputs need ("out")."""
    g = grid or make_grid(p)
    info = body_info(p)
    E = len(g.hexes)
    kd = np.zeros((E, 3))
    q = np.zeros(E)
    for b in np.unique(g.body):
        sel = g.body == b
        kd[sel] = np.asarray(info[int(b)][2], float) * 1e-3          # W/(mm K)
    # vias under a component: the board's through-plane conductivity in its footprint (every layer of it)
    kcu = float(p["k_cu"]) * 1e-3
    cen = np.c_[0.5 * (g.x[g.ijk[:, 0]] + g.x[g.ijk[:, 0] + 1]), 0.5 * (g.y[g.ijk[:, 1]] + g.y[g.ijk[:, 1] + 1])]
    is_board = (g.body >= BOARD) & (g.body < COMP)
    for c in p["comps"]:
        if int(c.get("vias", 0)) > 0:
            (x0, x1), (y0, y1) = _footprint(c)
            phi = closed.via_fraction(int(c["vias"]), float(c["via_d"]), float(c["via_t"]),
                                      float(c["L"]) * float(c["W"]))
            sel = is_board & (cen[:, 0] > x0) & (cen[:, 0] < x1) & (cen[:, 1] > y0) & (cen[:, 1] < y1)
            kd[sel, 2] = phi * kcu + (1 - phi) * kd[sel, 2]
    for i, c in enumerate(p["comps"]):
        if c["model"] == "block":
            sel = g.body == COMP + i
            V = g.volume[sel].sum()
            q[sel] = float(c["P"]) / V
    top_board = BOARD if p["board_model"] != "layers" else BOARD        # layer 1 is the top layer (body BOARD + 0)
    gax = _gravity(p)
    cool = {"mode": p["cooling"] if p["cooling"] in ("natural", "forced", "fixed") else "natural",
            "Ta": float(p["Ta"]), "U": float(p["U"]), "radiation": bool(int(p["radiation"])),
            "h_fixed": float(p["h_fixed"]), "g_axis": gax[0], "g_sign": gax[1]}
    links, unknowns, out = [], [], {"comps": []}
    zone, tops = still_space(p), []
    taken = set()                                     # (cell, side) used by a link or held group
    sink_i = comp_index(p, p.get("sink_on", "none"))
    _, sink_z0 = sink_boxes(p)
    for i, c in enumerate(p["comps"]):
        fp = _footprint(c)
        bc, bs = g.faces_on([top_board], 5, 0.0, fp)                  # the board's top faces under the component
        rec = {"name": str(c["name"]), "model": c["model"], "board": (bc, bs), "P": float(c["P"])}
        if c["model"] == "2R":
            A = float(c["L"]) * float(c["W"])
            j = len(unknowns)
            unknowns.append({"name": f"{c['name']} junction", "P": float(c["P"]), "G": {j + 1: 1.0 / float(c["Rjc"])}})
            case = {"name": f"{c['name']} case", "P": 0.0, "G": {j: 1.0 / float(c["Rjc"])}, "air": None}
            if sink_i == i:
                sc, ss = g.faces_on([SINK], 4, sink_z0, fp)
                links.append({"cells": sc, "sides": ss, "h": float(p["tim_k"]) * 1e-3 / (float(p["tim_t"]) * 1e-3),
                              "unknown": j + 1, "role": "sink"})
                taken |= set(zip(sc.tolist(), ss.tolist()))
            else:
                face = _facing(5, gax)
                Lc = A / (2 * (float(c["L"]) + float(c["W"]))) if face != "vertical" else \
                    (float(c["W"]) if gax[0] == 1 else float(c["H"]))
                # its top, and the piece of it under another package's heat sink by itself (still air)
                case["air"] = [{"A_mm2": sum((r[1] - r[0]) * (r[3] - r[2]) for r in rs), "facing": face, "L_mm": Lc,
                                "Lflow_mm": float(c["L"]), "eps": float(c["eps"]), "role": "components", "still": still,
                                "plane": float(c["H"]), "rects": rs, "short_mm": min(float(c["L"]), float(c["W"])),
                                "name": f"{c['name']} z+"}
                               for still, rs in zip((True, False), _split((*fp[0], *fp[1]), zone)) if rs]
                tops += case["air"]
            unknowns.append(case)
            links.append({"cells": bc, "sides": bs, "h": 1.0 / (float(c["Rjb"]) * A), "unknown": j, "role": "board"})
            taken |= set(zip(bc.tolist(), bs.tolist()))
            rec.update(j=j, c=j + 1)
        else:
            cells = np.nonzero(g.body == COMP + i)[0]
            tc, ts = g.faces_on([COMP + i], 5, float(c["H"]))
            rec.update(cells=cells, top=(tc, ts))
        out["comps"].append(rec)
    held = []
    ec, es = g.exposed()
    if int(p.get("edge_hold", 0)):
        sel = np.isin(g.body[ec], [b for b in info if BOARD <= b < COMP]) & (es < 4)
        held.append({"cells": ec[sel], "sides": es[sel], "T": float(p["edge_T"])})
        taken |= set(zip(ec[sel].tolist(), es[sel].tolist()))
    # cooled faces: every exposed face not taken, grouped by body, side and plane
    keep = np.array([(int(c_), int(s_)) not in taken for c_, s_ in zip(ec, es)], bool) if taken else \
        np.ones(len(ec), bool)
    ec, es = ec[keep], es[keep]
    ax = es // 2
    plane = np.where(es % 2 == 1, np.choose(ax, [g.x[g.ijk[ec, 0] + 1], g.y[g.ijk[ec, 1] + 1], g.z[g.ijk[ec, 2] + 1]]),
                     np.choose(ax, [g.x[g.ijk[ec, 0]], g.y[g.ijk[ec, 1]], g.z[g.ijk[ec, 2]]]))
    # (the board is one part here, however it is meshed: its edge is one face. Until 2026-12-25 every meshed layer's edge
    # was a plate of its own: 609 W/(m^2 K) on the 35 um copper, a quarter of the board's cooling through its edges)
    part = lambda b: BOARD if BOARD <= b < COMP else int(b)  # noqa: E731
    bodyx = {}
    for b, role, _ in boxes(p):
        lo, hi = bodyx.get(part(b.body), (b.lo, b.hi))
        bodyx[part(b.body)] = (np.minimum(lo, b.lo), np.maximum(hi, b.hi))
    body = np.where((g.body[ec] >= BOARD) & (g.body[ec] < COMP), BOARD, g.body[ec])
    still = np.zeros(len(ec), int)
    if zone:
        m = g.nodes[g.quads(ec, es)].mean(1)
        still = ((m[:, 0] > zone[0] + 1e-6) & (m[:, 0] < zone[1] - 1e-6) & (m[:, 1] > zone[2] + 1e-6) &
                 (m[:, 1] < zone[3] - 1e-6) & (m[:, 2] > -1e-6) & (m[:, 2] < zone[4] + 1e-6)).astype(int)
    S_, n_ = fin_gap(p) if sink_z0 is not None else None, int(p["fins"])
    along = [float(p["sink_W"]), float(p["sink_L"])] if fins_along_y(p) else [float(p["sink_L"]), float(p["sink_W"])]
    fins = None if S_ is None else {
        "kind": "flat" if gax[0] == 2 else "rise" if fins_along_y(p) else "shelf", "n": n_, "S": S_,
        "t": float(p["fin_t"]), "H": float(p["fin_h"]), "L": along[0], "W": along[1]}
    fin_side = 0 if fins_along_y(p) else 1                       # the axis across the fins
    air = []
    key = np.c_[body, es, np.round(plane, 6), still]
    uk, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.ravel()
    for k, (b, s, pl, in_still) in enumerate(uk):
        sel = inv == k
        cells, sides = ec[sel], es[sel]
        role, name, _, eps = info[int(b)]
        name = "board" if int(b) == BOARD else name
        face = _facing(int(s), gax)
        quads = g.quads(cells, sides)
        P3 = g.nodes[quads.reshape(-1)]
        ext = P3.max(0) - P3.min(0)
        A = float(g.areas(cells, sides).sum())
        if face == "vertical":
            Lc = float(ext[gax[0]])
        else:
            o = [a for a in range(3) if a != int(s) // 2]
            Lc = A / (2 * (ext[o[0]] + ext[o[1]]))
        lo, hi = bodyx[int(b)]
        a = {"cells": cells, "sides": sides, "role": role, "facing": face, "L_mm": float(Lc), "plane": float(pl),
             "Lflow_mm": float(hi[0] - lo[0]), "eps": float(eps), "still": bool(in_still),
             "short_mm": float(min(np.delete(ext, int(s) // 2))),
             "name": f"{name} {SIDE_NAMES[int(s)]}" + (" (in the still air)" if in_still else "")}
        # a narrow side, a fin's tip: it lies in the air layer of the part's large face and is cooled no better than that
        dx, dy = float(hi[0] - lo[0]), float(hi[1] - lo[1])
        tip = int(b) == SINK and int(s) == 5 and pl > float(lo[2]) + float(p["sink_t"]) + 1e-6
        if int(s) < 4 or tip:
            a["wide"] = {"facing": "vertical", "L_mm": dy} if gax[0] != 2 else \
                {"facing": "up", "L_mm": dx * dy / (2 * (dx + dy)), "short_mm": min(dx, dy)}
        if fins and int(b) == SINK and int(s) != 4:
            edge = (float(lo[fin_side]), float(hi[fin_side]))
            a["fins"] = dict(fins, between=(int(s) == 5 and not tip) or
                             (int(s) // 2 == fin_side and min(abs(pl - edge[0]), abs(pl - edge[1])) > 1e-6))
        air.append(a)
    # across the still space: from the heat sink's underside to the board and to the tops of low parts under it
    gaps = []
    under = next((i for i, a in enumerate(air) if a["still"] and int(a["sides"][0]) == 4 and a["role"] == "sink"), None)
    if under is not None:
        low = [(i, a, float(g.areas(a["cells"], a["sides"]).sum())) for i, a in enumerate(air)
               if a["still"] and int(a["sides"][0]) == 5]
        low += [(len(air) + i, t, t["A_mm2"]) for i, t in enumerate(tops) if t["still"]]
        gaps = [{"a": under, "b": i, "A_mm2": A, "d_mm": zone[4] - a["plane"], "name": a["name"].split(" (")[0]}
                for i, a, A in low]
    return {"grid": g, "kdiag": kd, "q": q, "air": air, "links": links, "held": held, "unknowns": unknowns,
            "cooling": cool, "out": out, "gaps": gaps, "rad": _radiation(p, g, air, tops) if cool["radiation"] else None}


def outputs(p, prob, r):
    """The study's outputs from one solver's result: {key: value} (keys as in output_list)."""
    g, T = prob["grid"], r["T"]
    o = {}
    tmax = float(T.max())
    for i, rec in enumerate(prob["out"]["comps"]):
        n = rec["name"]
        Ib, Ab = g.face_integral(T, *rec["board"])
        if rec["model"] == "2R":
            o[f"c{i}_Tj"] = float(r["u"][rec["j"]])
            o[f"c{i}_Tc"] = float(r["u"][rec["c"]])
            tmax = max(tmax, o[f"c{i}_Tj"])
        else:
            nodes = np.unique(g.hexes[rec["cells"]].ravel())
            o[f"c{i}_Tj"] = float(T[nodes].max())
            It, At = g.face_integral(T, *rec["top"])
            o[f"c{i}_Tc"] = It / At
        o[f"c{i}_Tb"] = Ib / Ab
    o["Tmax"] = tmax
    fl = r["flows"]
    for role in ("board", "components", "sink", "held"):
        if role in fl:
            o[f"Q_{role}"] = float(fl[role])
    return o


def output_list(p):
    """{key: (label, unit, tolerance)} of the scored outputs for these values."""
    if p.get("cooling") == "conjugate":
        from .cht import output_list as cht_outputs
        return cht_outputs(p)
    out = {}
    for i, c in enumerate(p["comps"]):
        n = str(c["name"])
        two = c["model"] == "2R"
        out[f"c{i}_Tj"] = (f"{n} junction" + (" (two-resistor model)" if two else " (hottest point of the package)"),
                           "°C", 0.002)
        out[f"c{i}_Tc"] = (f"{n} case (top face" + (", case node)" if two else ", mean)"), "°C", 0.002)
        out[f"c{i}_Tb"] = (f"{n} board under it (mean)", "°C", 0.002)
    out["Tmax"] = ("Highest temperature", "°C", 0.002)
    out["Q_board"] = ("Heat to the air from the board", "W", 0.005)
    out["Q_components"] = ("Heat to the air from the components", "W", 0.005)
    if comp_index(p, p.get("sink_on", "none")) is not None:
        out["Q_sink"] = ("Heat to the air from the heat sink", "W", 0.005)
    if int(p.get("edge_hold", 0)):
        out["Q_held"] = ("Heat into the held board edges", "W", 0.005)
    return out
