"""An electronics-cooling model from its values: a board (layer stack), components on its top face (each a heat
source: a block of its own material, or the two-resistor compact model), an optional finned heat sink on one
component with a thermal interface pad, and the cooling. Builds the boxes, the grid, every cell's conductivity and
heat source, the cooled faces with their correlation data, and the compact-model network (solve.py).

Coordinates (mm): the board spans x 0..L, y 0..W, z -t..0 (its top face at z = 0); components stand on it.
"""
from __future__ import annotations

import copy

import numpy as np

from . import closed
from .grid import Grid, Box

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
    "board_L": 100.0, "board_W": 80.0, "board_model": "orthotropic", "k_cu": 391.0, "k_d_xy": 0.4, "k_d_z": 0.4,
    "board_eps": 0.9,
    "cooling": "natural", "orientation": "horizontal", "Ta": 25.0, "U": 1.0, "radiation": 1, "h_fixed": 10.0,
    "edge_hold": 0, "edge_T": 40.0,
    "sink_on": "U1", "sink_L": 30.0, "sink_W": 30.0, "sink_t": 2.0, "fins": 7, "fin_t": 1.0, "fin_h": 15.0,
    "sink_k": 201.0, "sink_eps": 0.85, "tim_t": 100.0, "tim_k": 5.2,
    # board_cells 6 (was 2): the orthotropic board's cells through its thickness - with 2 a small package's rise came
    # out 5.8 % low (its board 7.6 %) on the default study, with 6 0.8 % (1.2 %), against 16 cells
    # (research_electronics_thermal.md section 16)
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
        ys = [y0 + W / 2 - ft / 2] if n == 1 else list(np.linspace(y0, y0 + W - ft, n))
        for j, y in enumerate(ys):
            out.append(Box(SINK, (x0, y, z0 + tb), (x0 + L, y + ft, z0 + tb + fh), f"fin {j + 1}"))
    return out, z0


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
            if int(p["fins"]) > 0 and (float(p["fin_t"]) <= 0 or int(p["fins"]) * float(p["fin_t"]) > float(p["sink_W"])):
                out.append("The fins do not fit on the base (fin count x thickness is more than the base width).")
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


def make_grid(p, extra_boxes=(), lo=None, hi=None, grade=None):
    bx = [b for b, _, _ in boxes(p)] + list(extra_boxes)
    hxy, hz = float(p["mesh_h"]), float(p["mesh_hz"])
    nmin = {}
    _, _, tb, per = board_k(p)
    if p["board_model"] == "layers":
        for i in range(len(per)):
            nmin[BOARD + i] = (1, 1, 1)
    else:
        nmin[BOARD] = (1, 1, max(int(p["board_cells"]), 1))
    nc = max(int(p["comp_cells"]), 1)
    for i, c in enumerate(p["comps"]):
        nmin[COMP + i] = (nc, nc, 2)
    nmin[SINK] = (nc, 1, 1)
    # the 2R footprints are no boxes: their edges are grid lines all the same (the board's faces under them)
    extra = [[], [], []]
    for c in p["comps"]:
        extra[0] += [float(c["x"]) - float(c["L"]) / 2, float(c["x"]) + float(c["L"]) / 2]
        extra[1] += [float(c["y"]) - float(c["W"]) / 2, float(c["y"]) + float(c["W"]) / 2]
        extra[2] += [float(c["H"])]
    g = Grid(bx, h=(hxy, hxy, hz), nmin=nmin, extra=extra, lo=lo, hi=hi, grade=grade)
    # a 2R footprint needs cells across it (its board faces carry the junction-to-board link)
    return g


def _footprint(c):
    return ((float(c["x"]) - float(c["L"]) / 2, float(c["x"]) + float(c["L"]) / 2),
            (float(c["y"]) - float(c["W"]) / 2, float(c["y"]) + float(c["W"]) / 2))


def board_top_bodies(p):
    return [BOARD] if p["board_model"] != "layers" else [BOARD]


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
                case["air"] = {"A_mm2": A, "facing": face, "L_mm": Lc, "Lflow_mm": float(c["L"]),
                               "eps": float(c["eps"]), "role": "components"}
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
    bodyx = {}
    for b, role, _ in boxes(p):
        lo, hi = bodyx.get(b.body, (b.lo, b.hi))
        bodyx[b.body] = (np.minimum(lo, b.lo), np.maximum(hi, b.hi))
    air = []
    key = np.c_[g.body[ec], es, np.round(plane, 6)]
    uk, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.ravel()
    for k, (b, s, pl) in enumerate(uk):
        sel = inv == k
        cells, sides = ec[sel], es[sel]
        role, name, _, eps = info[int(b)]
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
        air.append({"cells": cells, "sides": sides, "role": role, "facing": face, "L_mm": float(Lc),
                    "Lflow_mm": float(hi[0] - lo[0]), "eps": float(eps), "name": f"{name} {('x-', 'x+', 'y-', 'y+', 'z-', 'z+')[int(s)]}"})
    return {"grid": g, "kdiag": kd, "q": q, "air": air, "links": links, "held": held, "unknowns": unknowns,
            "cooling": cool, "out": out}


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
