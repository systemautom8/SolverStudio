"""Regression checks of the review of 2026-12-24 (manufacturing + 3-D magnetostatics findings M1 - M14) and of the
validation of 2026-12-25 (manufacturing, M15 on).

    python tests/check_review_1224_mfg.py [M1 M3 M4 ...]

Plain script: one PASS / FAIL line per check, "ALL PASS" at the end (exit code 1 otherwise).
  M1  residual stress on a 4-node (draft) mesh: a uniform temperature rise read right (free expansion: no stress, the
      strain alpha dT) and the fixtures' faces held whole (a bar held at both ends: sigma = -E alpha dT) - scikit-fem J2
      and CalculiX *PLASTIC
  M3  FEniCSx liquid fraction: a mould that does not melt reads 0 (as scikit-fem), not 1
  M4  additive manufacturing with latent heat: a bar built of molten layers on an insulated plate keeps its energy -
      the mean temperature at the end against the energy balance, both thermal solvers
  M6  a weld path piece along the depth direction is refused (it gave the source no frame: heat dropped / NaN)
  M7  casting bodies: every body not named as a mould; an interface coefficient without the casting bodies refused
  M8  additive manufacturing: a temperature or heat-power load on a face not built yet acts only once it is built, the
      same in both thermal solvers (heat power: the face's own flux density on the built part - energy balance)
  M9  a probe point far outside the part is refused (it snapped to the nearest node)
  M10 welding on a material without melting data is refused (no liquidus: no fusion zone)
  M11 3-D magnetostatics: no force output on air bodies by default
  M14 residual stress on: the FEniCSx chain is offered only with CalculiX installed
  M15 a roller holds (it was left out without a word); what the residual stress solvers cannot hold is refused by name
  M16 a connection that is not Bonded is refused by name (Free was offered and taken as bonded)
  M17 a material without conductivity, specific heat, expansion or yield strength is refused by name where it is needed
  M18 metal poured below its melting range, a weld on a part that is molten from the start: refused
  M19 the verdict compares what the window shows: largest stress and plastic strain, the last point to freeze, the share
      still liquid, the coldest point of a build
  M20 the share still liquid is a share of the volume, not of the mesh's nodes
  M21 two metals in one weld: each is molten above its own liquidus
  M22 fusion zone width: left of the path + right of it; a path along the model's edge is said to show one side
  M23 a weld whose source moves too far in one time step or one load step, layers laid faster than the time steps: refused
      with the number of steps that is enough
  M24 a layer without an element of its own is refused (its metal was laid together with a neighbour's)
  M25 fixtures that let the part slide or turn as a whole are refused, the free motion named
  M26 a "Metal mould" is a mould, not the casting
  M27 strength that falls with temperature and kinematic hardening, exact: code_aster HSNV100 through the study's path
  M28 residual stress of a measured bar heated four times (Satoh test, 316L): hot strength, hardening wiped out by the
      first heating
  M29 the window says what is not in the model, with the right numbers for radiation
  M30 all the heat of a weld arrives, and no more: an L-shaped path, an unsymmetric source, a late start, both solvers
  M31 a casting solid after a few time steps and a part that is still hot at the end are said so under the results
  M32 a weld path that needs more elements than can be solved is refused with the size that can; larger elements along the
      path are said to be less accurate; the window's mesh check makes the elements along the path smaller too
(M12 Newton stall tests run in the solver itself: tests/bench_mag3d.py. The measured and published cases with several
meshes and steps: tests/bench_manufacturing_ref.py.)
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model  # noqa: E402
from solverstudio.modules.manufacturing import process  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "review_1224_mfg")
BAD = []


def report(tag, ok, text):
    print(f"{tag} {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)
    return ok


def metal(name, rho, k, c, L, Tm, half=0.5):
    m = materials.Material(name, rho, 200.0, 0.3, 0, 0, 0).to_dict()
    m.update(k_wmk=k, cp=c, latent_heat=L, t_solidus=Tm - half, t_liquidus=Tm + half)
    return m


def plain(name, rho, k, c):
    m = materials.Material(name, rho, 200.0, 0.3, 0, 0, 0).to_dict()
    m.update(k_wmk=k, cp=c)
    return m


def heat_solvers():
    return [n for n in process.SOLVERS if n in process.available()]


# ------------------------------------------------------------------------------------------------------------ M1
def m1():
    from solverstudio.modules.manufacturing import mech
    from solverstudio.modules.structural.run_calculix import available as ccx_ok
    E, NU, AL, DT = 200e3, 0.3, 12e-6, 100.0
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 4, "z": 4}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh", 2.0, 0.5, os.path.join(OUT, "M1", "mesh"))         # 4-node tetrahedra
    report("M1", m.tets.shape[1] == 4, f"the draft mesh has {m.tets.shape[1]}-node tetrahedra ({len(m.tets)})")
    n = len(m.tets)
    mat = dict(E=np.full(n, E), nu=np.full(n, NU), alpha=np.full(n, AL), sy=np.full(n, 1e30), H=np.zeros(n))
    frames = np.array([np.full(len(m.nodes), 20.0), np.full(len(m.nodes), 20.0 + DT)])
    X = m.nodes
    x0, y0, z0 = X.min(0)
    cases = {
        # free expansion: one roller per axis (x = -10, y = -2, z = 0) - no stress, u = alpha dT (x - x0)
        "free": [model.Fixture("fix_x", [m.find_face([-10, 0, 2])]), model.Fixture("fix_y", [m.find_face([0, -2, 2])]),
                 model.Fixture("fix_z", [m.find_face([0, 0, 0])])],
        # held at both ends (rollers): sigma_xx = -E alpha dT everywhere, u_y = (1 + nu) alpha dT (y - y0)
        "held": [model.Fixture("fix_x", [m.find_face([-10, 0, 2])]), model.Fixture("fix_x", [m.find_face([10, 0, 2])]),
                 model.Fixture("fix_y", [m.find_face([0, -2, 2])]), model.Fixture("fix_z", [m.find_face([0, 0, 0])])],
    }
    names = ["scikit-fem"] + (["CalculiX"] if ccx_ok() else [])
    for case, fx in cases.items():
        st = model.StructStudy(name="m1", type="manufacturing", material=metal("M1", 7800, 30, 500, 2e5, 1400),
                               quadratic=False)
        st.fixtures = fx
        for name in names:
            wd = os.path.join(OUT, "M1", case, name)
            try:
                jp = mech.prepare(st, m, frames, np.array([0.0, 1.0]), np.full(n, -np.inf), wd, T_ref=20.0, mat=mat)
                r = mech.run(name, jp, wd)
            except Exception as e:  # noqa: BLE001
                report("M1", False, f"{case} {name} failed: {e}")
                continue
            S, u = np.asarray(r["stress"]), np.asarray(r["disp"])
            if case == "free":
                eu = np.abs(u[:, 0] - AL * DT * (X[:, 0] - x0)).max() / (AL * DT * 20)
                ev = np.abs(u[:, 1] - AL * DT * (X[:, 1] - y0)).max() / (AL * DT * 4)
                sv = float(np.abs(S).max())
                report("M1", eu < 2e-5 and ev < 2e-5 and sv < 1e-6 * E * AL * DT,
                       f"{name}, free expansion by {DT:g} K on 4-node tets: u_x, u_y = alpha dT x to {max(eu, ev):.1e} "
                       f"(the end moves {u[:, 0].max():.6f} mm, exact {AL * DT * 20:.6f}), largest stress {sv:.2e} MPa "
                       "[bands: displacements 2e-5 (CalculiX writes 6 digits), stress 1e-6]")
            else:
                sx = -E * AL * DT
                es = np.abs(S[:, 0] - sx).max() / abs(sx)
                ox = float(np.abs(S[:, 1:]).max()) / abs(sx)
                ev = np.abs(u[:, 1] - (1 + NU) * AL * DT * (X[:, 1] - y0)).max() / ((1 + NU) * AL * DT * 4)
                ux = float(np.abs(u[:, 0]).max())
                report("M1", es < 1e-6 and ox < 1e-6 and ev < 2e-5 and ux < 1e-9,
                       f"{name}, bar held at both ends heated by {DT:g} K on 4-node tets: sigma_xx {S[:, 0].min():.4f} .. "
                       f"{S[:, 0].max():.4f} MPa (exact {sx:.4f}, {es:.1e}), other stresses {ox:.1e} of it, u_y = "
                       f"(1 + nu) alpha dT y to {ev:.1e}, largest u_x {ux:.1e} mm [bands: stress 1e-6, u_y 2e-5]")


# ------------------------------------------------------------------------------------------------------------ M3
def runs(st, m, tag, solvers=None):
    out = {}
    names = solvers or heat_solvers()
    report(tag, len(names) == 2, f"both thermal solvers installed: {names}")
    for n in names:
        try:
            out[n] = process.run(n, st, m, os.path.join(OUT, tag, n.replace(" ", "_")))
        except Exception as e:  # noqa: BLE001
            report(tag, False, f"{n} failed: {e}")
    return out


def bar_parts(parts, size, tag):
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True,
           "dims": {"parts": [{"kind": "box", "p0": p0, "size": sz, "name": nm} for nm, p0, sz in parts]}}
    return mesher.run_mesher(geo, "mesh2", size, 0.5, os.path.join(OUT, tag, "mesh"))


def m3():
    """A casting bar poured into a mould bar (perfect contact): the mould does not melt - its nodes read liquid
    fraction 0 in every frame, in both solvers."""
    m = bar_parts([("Mould", [-10, -0.5, -0.5], [10, 1, 1]), ("Casting", [0, -0.5, -0.5], [10, 1, 1])], 0.7, "M3")
    cb = [b for b, nm in zip(m.bodies, m.body_names) if "Cast" in nm]
    mould = plain("M3 mould", 3000.0, 5.0, 800.0)
    st = model.StructStudy(name="m3", type="manufacturing", material=metal("M3 metal", 7000, 50, 500, 250e3, 1000),
                           quadratic=True)
    st.body_materials = {str(b): mould for b in m.bodies if b not in cb}
    st.cp, st.conductivity, st.t_end, st.n_steps = 500.0, 50.0, 2.0, 20
    st.mfg = {"process": "casting", "t_pour": 1050.0, "t_mould": 20.0, "cast_bodies": cb}
    st.loads = [model.Load("temperature", [m.find_face([-10, 0, 0])], 20.0)]
    only_mould = np.setdiff1d(process.body_nodes(m, [b for b in m.bodies if b not in cb]), process.body_nodes(m, cb))
    metal_n = np.setdiff1d(process.body_nodes(m, cb), process.body_nodes(m, [b for b in m.bodies if b not in cb]))
    for n, r in runs(st, m, "M3").items():
        lf = np.asarray(r.liquid_frames)
        report("M3", float(np.abs(lf[:, only_mould]).max()) == 0.0 and float(lf[0, metal_n].min()) > 1.0 - 1e-12,
               f"{n}: liquid fraction of the {len(only_mould)} mould nodes, largest over {len(lf)} frames "
               f"{float(np.abs(lf[:, only_mould]).max()):.3g} (it does not melt: 0), of the metal at the pour "
               f"{float(lf[0, metal_n].min()):.3g} .. {float(lf[0, metal_n].max()):.3g} (1)")


# ------------------------------------------------------------------------------------------------------------ M4
def am_bar(tag, size=0.5):
    """A1 of bench_manufacturing: a 1 x 1 mm bar, a 10 mm build plate and four 1 mm layers on top (bodies)."""
    parts = [("Build plate", [-0.5, -0.5, -10], [1, 1, 10])]
    parts += [("Wall", [-0.5, -0.5, float(k)], [1, 1, 1]) for k in range(4)]
    m = bar_parts(parts, size, tag)
    plate = [b for b, nm in zip(m.bodies, m.body_names) if "plate" in nm.lower()]
    return m, plate


def mean_T(m, T):
    T4, _parent, _t3, _f3 = process.linear_parts(m)
    X = m.nodes[T4]
    vol = np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6
    return float((np.asarray(T)[T4].mean(axis=1) * vol).sum() / vol.sum())


def m4():
    """Layers laid molten (at the liquidus, all latent heat in) every 2 s on an insulated plate at 20 degC, then left
    to even out below the solidus: no heat leaves, so the mean temperature at the end is the energy balance
    (10 T0 + 4 (T_dep + L / c)) / 14 exactly - with the latent heat of every layer."""
    RHO, K, C, L, TM, HALF, T0 = 7800.0, 30.0, 500.0, 250e3, 1000.0, 15.0, 20.0
    TD = TM + HALF                                     # the liquidus: fully molten
    m, plate = am_bar("M4")
    st = model.StructStudy(name="m4", type="manufacturing", material=metal("M4 metal", RHO, K, C, L, TM, HALF),
                           quadratic=True)
    st.cp, st.conductivity, st.t_init, st.t_end, st.n_steps = C, K, T0, 40.0, 160
    st.mfg = {"process": "am", "plate_bodies": plate, "layer": 1.0, "layer_time": 2.0, "t_dep": TD,
              "build_dir": [0, 0, 1], "probes": [[0, 0, 3.5]]}
    st.loads = [model.Load("convection", [m.find_face([0, 0, -10])], 1e-12, value2=T0)]
    ex = (10 * T0 + 4 * (TD + L / C)) / 14.0
    for n, r in runs(st, m, "M4").items():
        mean, top = mean_T(m, r.temp), float(np.max(r.temp))
        report("M4", top < TM - HALF and abs(mean - ex) / (TD - T0) < 1e-4,
               f"{n}: mean temperature at 40 s {mean:.4f} degC (energy balance with every layer's latent heat "
               f"{ex:.4f}, {(mean - ex) / (TD - T0) * 100:+.4f} % of T_dep - T0; without it "
               f"{(10 * T0 + 4 * TD) / 14:.2f}), hottest {top:.1f} degC (below the solidus {TM - HALF:g}: all solid) "
               "[band 0.01 %]")


# ------------------------------------------------------------------------------------------------------------ M8
def m8():
    """Loads on faces built later. (a) 20 degC held on the side face of the top layer only: before that layer is laid
    (t = 6 s) its face does not exist and holds nothing - at a node it shares with the layer below both solvers agree;
    after it, both hold it. (b) A heat power on the side faces of the four layers: the face built so far takes the
    finished face's flux density - the energy balance P (2 x 1 + 2 x 2 + 2 x 3 + 6 x 4) / 4 s, both solvers."""
    RHO, K, C, T0, TD = 7800.0, 30.0, 500.0, 20.0, 1000.0
    m, plate = am_bar("M8")
    mat = plain("M8 metal (no melting)", RHO, K, C)
    base = dict(process="am", plate_bodies=plate, layer=1.0, layer_time=2.0, t_dep=TD, build_dir=[0, 0, 1])
    st = model.StructStudy(name="m8a", type="manufacturing", material=mat, quadratic=True)
    st.cp, st.conductivity, st.t_init, st.t_end, st.n_steps = C, K, T0, 12.0, 240
    st.mfg = dict(base, probes=[[0.5, 0.0, 3.0], [0.0, 0.0, 2.5]])
    top_side = m.find_face([0.5, 0, 3.5])
    st.loads = [model.Load("convection", [m.find_face([0, 0, -10])], 1e-12, value2=T0),
                model.Load("temperature", [top_side], 20.0)]
    res = runs(st, m, "M8a")
    if len(res) == 2:
        a, b = (r.mfg for r in res.values())
        i6 = int(np.argmin(np.abs(a["probe_t"] - 6.0)))
        d6 = float(np.abs(a["probe_T"][i6] - b["probe_T"][i6]).max()) / (TD - T0)
        de = float(np.abs(a["probe_T"][-1] - b["probe_T"][-1]).max()) / (TD - T0)
        report("M8", d6 < 0.01 and de < 0.01 and min(a["probe_T"][i6][0], b["probe_T"][i6][0]) > 100.0,
               f"temperature on the top layer's face: at {a['probe_t'][i6]:g} s (layer not laid) the shared node "
               f"{a['probe_T'][i6][0]:.2f} / {b['probe_T'][i6][0]:.2f} degC (not held: hot), at the end "
               f"{a['probe_T'][-1][0]:.2f} / {b['probe_T'][-1][0]:.2f} (held 20) - solvers differ by "
               f"{max(d6, de) * 100:.3f} % of T_dep - T0 [band 1 %]")
    P = 0.5
    st = model.StructStudy(name="m8b", type="manufacturing", material=mat, quadratic=True)
    st.cp, st.conductivity, st.t_init, st.t_end, st.n_steps = C, K, T0, 12.0, 240
    st.mfg = dict(base, probes=[[0.0, 0.0, 0.5]])
    sides = [m.find_face([0.5, 0, k + 0.5]) for k in range(4)]
    st.loads = [model.Load("convection", [m.find_face([0, 0, -10])], 1e-12, value2=T0),
                model.Load("heat_flux", sides, P)]
    rc = RHO * C * 1e-9                                 # J / (mm^3 K)
    ex = (10 * T0 + 4 * TD) / 14 + P * (2 * 1 + 2 * 2 + 2 * 3 + 6 * 4) / 4 / (rc * 14)
    for n, r in runs(st, m, "M8b").items():
        mean = mean_T(m, r.temp)
        report("M8", abs(mean - ex) / (TD - T0) < 1e-4,
               f"{n}: heat power {P:g} W on the four layers' faces, mean temperature at 12 s {mean:.4f} degC (energy "
               f"balance, the built face at the finished face's flux density: {ex:.4f}; the whole power from the "
               f"start would give {(10 * T0 + 4 * TD) / 14 + P * 12 / (rc * 14):.2f}) [band 0.01 %]")


# ------------------------------------------------------------------------------------------------------------ M6
def weld_study(path, depth=(0.0, 0.0, -1.0), material=None):
    st = model.StructStudy(name="w", type="manufacturing",
                           material=material or materials.get("AISI 316 Stainless, annealed").to_dict())
    st.t_end, st.n_steps = 10.0, 60
    st.mfg = {"process": "welding", "power": 500.0, "speed": 5.0, "path": path, "depth_dir": list(depth)}
    st.loads = [model.Load("convection", [1], 10.0, value2=20.0)]
    return st


def m6():
    bad = process.issues(weld_study([[0, 0, 3], [10, 0, 3], [10, 0, -5]]))
    ok_ = process.issues(weld_study([[0, 0, 3], [10, 0, 3], [10, 8, 3]]))
    tilt = process.issues(weld_study([[0, 0, 3], [10, 0, 3]], depth=(0.05, 0.0, -1.0)))
    dup = process.issues(weld_study([[0, 0, 3], [0, 0, 3], [10, 0, 3]]))
    report("M6", any("piece 2" in i and "depth direction" in i for i in bad) and not ok_ and not tilt
           and any("same point" in i for i in dup),
           f"a path piece along the depth direction refused: {bad}; an L-shaped path over the surface {ok_}; a depth "
           f"direction tilted 3 degrees {tilt}; a repeated point: {dup}")


# ------------------------------------------------------------------------------------------------------------ M7
class _Mesh:
    def __init__(self, names):
        self.bodies = list(range(1, len(names) + 1))
        self.body_names = list(names)


def m7():
    st = model.StructStudy(name="c", type="manufacturing")
    st.mfg = {"process": "casting"}
    two = process.cast_bodies(st, _Mesh(["Body 1", "Body 2", "Sand mould"]))
    one = process.cast_bodies(st, _Mesh(["Body 1", "Body 2"]))
    named = process.cast_bodies(st, _Mesh(["Casting", "Riser", "Sand mould"]))
    report("M7", two == [1, 2] and one == [1] and named == [1],
           f"casting bodies: two bodies in a named mould {two} (both), two unnamed bodies {one} (the first), named "
           f"'Casting' {named}")
    # an interface coefficient: only the casting-mould faces are split; without the casting bodies it is refused
    st.connections = [{"face": 10, "a": 1, "b": 3, "type": "bonded"}, {"face": 11, "a": 1, "b": 2, "type": "bonded"},
                      {"face": 12, "a": 2, "b": 3, "type": "bonded"}]
    st.mfg = {"process": "casting", "ihtc": 1000.0, "cast_bodies": [1, 2]}
    _st, geo = process.effective(st, {"kind": "box"})
    st.mfg = {"process": "casting", "ihtc": 1000.0}
    try:
        process.effective(st, {"kind": "box"})
        raised = ""
    except ValueError as e:
        raised = str(e)
    flagged = [i for i in process.issues(st) if "casting bodies" in i]
    report("M7", sorted(geo.get("split_faces", [])) == [10, 12] and "casting" in raised and flagged,
           f"casting bodies 1, 2 in mould 3: split faces {geo.get('split_faces')} (casting-mould only: 10, 12); "
           f"none chosen: effective() refuses ('{raised}'), issues() {flagged}")


# ------------------------------------------------------------------------------------------------------------ M9
def m9():
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 4, "z": 4}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", 2.0, 0.5, os.path.join(OUT, "M9", "mesh"))
    inside = process.nearest_nodes(m, [[0.3, 0.1, 2.2], [10.0, 2.0, 4.0], [10.4, 0, 2]])
    try:
        process.nearest_nodes(m, [[0, 0, 2], [0, 0, 30]])
        msg = ""
    except ValueError as e:
        msg = str(e)
    report("M9", len(inside) == 3 and "P2" in msg and "inside the part" in msg,
           f"probes inside / on a corner / 0.4 mm off the end: nodes {inside}; a probe 26 mm above the part: '{msg}'")


# ------------------------------------------------------------------------------------------------------------ M10
def m10():
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 12, "z": 3}, "scale_to_mm": 1.0}
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "M10", "tess"))
    path = [[-6, 0, 3], [6, 0, 3]]
    st = weld_study(path, material=plain("Steel without melting data", 7800, 30, 500))
    st.t_end = 3.0
    no_data = [i for i in process.issues(st, tess) if "melting data" in i]
    st2 = weld_study(path)
    st2.t_end = 3.0
    with_data = process.issues(st2, tess)
    report("M10", no_data and not with_data, f"welding a material without melting data refused: {no_data}; 316 "
           f"(solidus, liquidus, latent heat in the library): {with_data}")


# ------------------------------------------------------------------------------------------------------------ M11
def m11():
    from solverstudio.modules.mag3d import mag3d
    from solverstudio.modules.mag3d.m3mesh import AIR_TAG
    from solverstudio.core.mesher import unique_names

    class M:
        pass
    m = M()
    ref = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [.5, 0, 0], [.5, .5, 0], [0, .5, 0], [0, 0, .5],
                    [.5, 0, .5], [0, .5, .5]], float)
    tags = [AIR_TAG, 1, 2, 3]
    m.nodes = np.concatenate([ref + 3.0 * i for i in range(4)])
    m.tets = np.arange(40).reshape(4, 10)
    m.tet_body = np.array(tags)
    m.bodies = tags
    m.body_names = unique_names(["Air", "magnet", "magnet", "Body 3"])
    prob = {"regions": {str(AIR_TAG): {"kind": "air", "mu_r": 1.0},
                        "1": {"kind": "magnet", "mu_r": 1.05, "Br": [0.0, 0.0, 1.2]},
                        "2": {"kind": "magnet", "mu_r": 1.05, "Br": [0.0, 0.0, 1.2]},
                        "3": {"kind": "air", "mu_r": 1.0}}}
    asked = []

    def fake_force(prob_, mesh_, B_, body, shell=None):
        asked.append(int(body))
        return np.array([1.0, 2.0, 3.0]), 1.0, 10.0
    fake_force.last_layers = 3.0
    st = model.StructStudy(name="m", type="mag3d")
    st.mag3d = {"bodies": {"1": {"kind": "magnet"}, "2": {"kind": "magnet"}, "3": {"kind": "air"}}}
    keep = mag3d.force
    mag3d.force = fake_force
    try:
        res = mag3d.evaluate(st, prob, m, {"B_el": np.zeros((4, 10, 3)), "solver": "x"})
    finally:
        mag3d.force = keep
    r = model.StructResult(solver="x", nodes=m.nodes)
    r.mag = res
    keys = [k for k in mag3d.key_outputs(st, r) if k.startswith("force on")]
    report("M11", sorted(asked) == [1, 2] and len(keys) == 6,
           f"forces by default on {sorted(asked)} (the magnets; not the air body 3), keys {keys} (two magnets of one "
           "name: 'magnet', 'magnet (2)' - names made unique by the mesh)")


# ------------------------------------------------------------------------------------------------------------ M14
def m14():
    from solverstudio.modules.structural import run_calculix
    st = model.StructStudy(name="w", type="manufacturing")
    st.mfg = {"process": "welding", "mech": True}
    keep = run_calculix.available
    try:
        run_calculix.available = lambda: False
        without = process.available(st)
        st.mfg["mech"] = False
        thermal_only = process.available(st)
        st.mfg["mech"] = True
        run_calculix.available = lambda: True
        with_ccx = process.available(st)
    finally:
        run_calculix.available = keep
    have = process.available()
    report("M14", "FEniCSx" not in without and thermal_only == have and with_ccx == have,
           f"residual stress without CalculiX: {without} (the FEniCSx chain needs it); thermal only {thermal_only}; "
           f"with CalculiX {with_ccx}")


def m15():
    """A roller holds (validation inventory 2026-12-25: the window offers Roller/Slider, the solver input left it out and,
    next to any other fixture, nobody said so). The bar of bench_manufacturing M1 between two rollers on its ends, free
    sideways, heated by 500 K and cooled back: exact uniaxial elastic-plastic stress, on both solvers and on 10- and
    4-node meshes; without the rollers the bar is free and stress-free. A roller on a round face, and a fixture this
    stage does not know, are refused by name."""
    from solverstudio.modules.manufacturing import mech
    E, NU, AL, SY, H = 200e3, 0.3, 12e-6, 250.0, 2000.0
    path = [0, 100, 200, 300, 400, 500, 375, 250, 125, 0]
    ex = mech.uniaxial_constrained(E, AL, SY, H, path)[-1]
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 4, "z": 4}, "scale_to_mm": 1.0}
    for mode in ("mesh2", "mesh"):
        m = mesher.run_mesher(geo, mode, 2.0, 0.5, os.path.join(OUT, "M15", mode))
        n = len(m.tets)
        mat = dict(E=np.full(n, E), nu=np.full(n, NU), alpha=np.full(n, AL), sy=np.full(n, SY), H=np.full(n, H))
        frames = np.array([np.full(len(m.nodes), 20.0 + d) for d in path])
        mid = np.linalg.norm(m.nodes - np.array([0, 0, 2]), axis=1) < 3.0
        st = model.StructStudy(name="m15", type="manufacturing", material=metal("M15", 7800, 30, 500, 2e5, 1400),
                               quadratic=mode == "mesh2")
        st.fixtures = [model.Fixture("roller", [m.find_face([-10, 0, 2])]), model.Fixture("roller", [m.find_face([10, 0, 2])]),
                       model.Fixture("fix_y", [m.find_face([0, -2, 2])]), model.Fixture("fix_z", [m.find_face([0, 0, 0])])]
        for name in ("scikit-fem", "CalculiX"):
            wd = os.path.join(OUT, "M15", mode + "_" + name)
            jp = mech.prepare(st, m, frames, np.arange(len(path), dtype=float), np.full(n, -np.inf), wd, T_ref=20.0, mat=mat)
            r = mech.run(name, jp, wd)
            sxx = float(np.asarray(r["stress"])[mid, 0].mean())
            report("M15", abs(sxx - ex) / SY < 0.01, f"{name}, {'10' if mode == 'mesh2' else '4'}-node: residual stress between two "
                   f"rollers {sxx:.2f} MPa (exact {ex:.2f}, a free bar 0) [band 1 % of the yield strength]")
    cyl = mesher.run_mesher({"kind": "cylinder", "path": "", "dims": {"r": 5, "h": 10}, "scale_to_mm": 1.0}, "mesh", 3.0, 0.5,
                            os.path.join(OUT, "M15", "cyl"))
    side = cyl.find_face([5, 0, 5])
    ncyl = len(cyl.tets)
    mc = dict(E=np.full(ncyl, E), nu=np.full(ncyl, NU), alpha=np.full(ncyl, AL), sy=np.full(ncyl, SY), H=np.full(ncyl, H))
    for kind, word in (("roller", "flat"), ("hinge", "Hinge")):
        st = model.StructStudy(name="m15", type="manufacturing", material=metal("M15", 7800, 30, 500, 2e5, 1400))
        st.fixtures = [model.Fixture("fixed", [cyl.find_face([0, 0, 0])]), model.Fixture(kind, [side], "Side support")]
        try:
            mech.prepare(st, cyl, np.full((2, len(cyl.nodes)), 20.0), np.arange(2.0), np.full(ncyl, -np.inf),
                         os.path.join(OUT, "M15", "refuse"), T_ref=20.0, mat=mc)
            said = "nothing"
        except ValueError as e:
            said = str(e)
        report("M15", "Side support" in said and word in said, f"{kind} on a round face, next to a fixed face: {said}")
    st = model.StructStudy(name="m15", type="manufacturing", material=metal("M15", 7800, 30, 500, 2e5, 1400))
    st.mfg = {"process": "welding", "mech": True, "path": [[-5, 0, 4], [5, 0, 4]], "speed": 5.0}
    st.fixtures = [model.Fixture("roller", [1])]
    left = [i for i in process.issues(st) if "needs fixtures" in i]
    report("M15", not left, f"a part held by rollers alone counts as held: {left or 'no complaint'}")


def held_bar(tag, size=4.0, dims=(20, 4, 4)):
    """A bar along x between two fixed-x ends, free sideways: a uniform temperature makes a uniform uniaxial stress, so one
    coarse mesh of second-order elements holds the exact field."""
    geo = {"kind": "box", "path": "", "dims": dict(zip("xyz", dims)), "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", size, 0.5, os.path.join(OUT, tag, "mesh"))
    a, b, c = (d / 2 for d in dims)
    fx = [model.Fixture("fix_x", [m.find_face([-a, 0, c])]), model.Fixture("fix_x", [m.find_face([a, 0, c])]),
          model.Fixture("fix_y", [m.find_face([0, -b, c])]), model.Fixture("fix_z", [m.find_face([0, 0, 0])])]
    return m, fx


def bar_stress(st, m, temps, tag, name):
    """The study's own path (mech.element_mech, prepare, run) for a uniform temperature history: mean axial stress, plastic
    strain and u_y / width at the end."""
    from solverstudio.modules.manufacturing import mech
    wd = os.path.join(OUT, tag, name)
    frames = np.repeat(np.asarray(temps, float)[:, None], len(m.nodes), axis=1)
    jp = mech.prepare(st, m, frames, np.arange(len(temps), dtype=float), np.full(len(m.tets), -np.inf), wd)
    r = mech.run(name, jp, wd)
    X, u = m.nodes, np.asarray(r["disp"])
    top = X[:, 1] > X[:, 1].max() - 1e-9
    return (float(np.asarray(r["stress"])[:, 0].mean()), float(np.asarray(r["peeq"]).mean()),
            float(u[top, 1].mean()) / float(np.ptp(X[:, 1])))


def m27():
    """code_aster HSNV100 (F. Voldoire, V7.22.100, analytical): a bar held in one direction is heated at 1 degC/s from
    0 degC; E 200 GPa, slope after yield 50 GPa, nu 0.3, expansion 1e-5 /K, yield 400 (1 - T / 100) MPa. Exact: it yields at
    66.67 degC; at 80 degC the stress is -100 MPa, the plastic strain 3.0e-4 and the strain sideways 1.1e-3, at 90 degC
    -75 MPa, 5.25e-4 and 1.275e-3. https://ericca.uqtr.ca/fr14.4/man_v/v7/v7.22.100.pdf  Limit, set before the first run:
    1 % of each value - the stress is uniform and the return to the yield surface exact on this path, so only the
    solvers' own stopping rules and printed digits are left (well below); 3 % is the verdict's band."""
    m, fx = held_bar("M27")
    mat = plain("M27 HSNV100", 7800.0, 30.0, 500.0)
    mat.update(E=200.0, nu=0.3, yield_mpa=400.0, uts_mpa=500.0, eps_u=0.1, alpha=1e-5,
               hot_yield=[[0.0, 1.0, 1.0], [99.0, 0.01, 1.0]])
    st = model.StructStudy(name="m27", type="manufacturing", material=mat, quadratic=True)
    st.alpha, st.t_init, st.tangent_mpa, st.fixtures = 1e-5, 0.0, 50000.0, fx
    for T_end, s_ex, p_ex, e_ex in ((80.0, -100.0, 3.0e-4, 1.1e-3), (90.0, -75.0, 5.25e-4, 1.275e-3)):
        for name in ("scikit-fem", "CalculiX"):
            try:
                s, p, e = bar_stress(st, m, np.arange(0.0, T_end + 1.0, 10.0), "M27", name)
            except Exception as ex_:  # noqa: BLE001
                report("M27", False, f"{name} failed: {ex_}")
                continue
            report("M27", max(abs(s / s_ex - 1), abs(p / p_ex - 1), abs(e / e_ex - 1)) < 0.01,
                   f"{name}: bar held in one direction at {T_end:g} degC, yield falling with temperature: stress {s:.3f} MPa "
                   f"(exact {s_ex:g}), plastic strain {p * 100:.5f} % ({p_ex * 100:.4f}), strain sideways {e * 100:.5f} % "
                   f"({e_ex * 100:.4f}) [band 1 % of each]")


SATOH = dict(peaks=(1125.0, 932.0, 685.0, 473.0), measured=(303.0, 316.0, 325.0, 327.0), E=195.6, sy=286.0, et=2400.0,
             alpha=18.12e-6)


def satoh_study(fx):
    """The measured 316L of L. Depradeux (thesis, INSA Lyon 2004; code_aster V7.22.140) entered as a user would: the
    tensile test at room temperature (E, yield 286 MPa, slope 2400 MPa), the mean expansion to 600 degC; how the strength
    falls with temperature is NOT the measured steel's but the program's own table for 316."""
    mat = materials.get("AISI 316 Stainless, annealed").to_dict()
    mat.update(name="316L, Depradeux", hot_like="AISI 316 Stainless, annealed", E=SATOH["E"], yield_mpa=SATOH["sy"],
               alpha=SATOH["alpha"])
    st = model.StructStudy(name="satoh", type="manufacturing", material=mat, quadratic=True)
    st.alpha, st.t_init, st.tangent_mpa, st.fixtures = SATOH["alpha"], 20.0, SATOH["et"], fx
    return st


def satoh_path(cycles, n):
    """20 -> peak -> 20 degC, n load steps up and n down."""
    T = [20.0]
    for p in SATOH["peaks"][:cycles]:
        T += list(np.linspace(20.0, p, n + 1)[1:]) + list(np.linspace(p, 20.0, n + 1)[1:])
    return T


def m28():
    """A 316L bar held at both ends, heated to 1125, 932, 685 and 473 degC and cooled each time (Satoh test, measured by
    L. Depradeux, thesis INSA Lyon 2004; tables and stresses in code_aster V7.22.140 HSNV140,
    https://ericca.uqtr.ca/fr14.4/man_v/v7/v7.22.140.pdf pages 3 to 8). Measured after the fourth cooling: 327 MPa. Limit:
    10 %, the source's own tolerance on the measured values. Until 2026-12-25 the study gave 482 MPa here (+47 %): every
    heating added its plastic strain to the strength, and melting or annealing never wiped it out."""
    m, fx = held_bar("M28")
    st = satoh_study(fx)
    want = SATOH["measured"][-1]
    for name in ("scikit-fem", "CalculiX"):
        try:
            s, _p, _e = bar_stress(st, m, satoh_path(4, 8), "M28", name)
        except Exception as ex_:  # noqa: BLE001
            report("M28", False, f"{name} failed: {ex_}")
            continue
        report("M28", abs(s / want - 1) < 0.10, f"{name}: residual stress of the bar after four heatings {s:.1f} MPa "
               f"(measured {want:g}, {(s / want - 1) * 100:+.1f} %) [band 10 %, the source's own]")


# ---------------------------------------------------------------------------------------- 2026-12-25: what is refused
def two_boxes(tag, names, mode="tess", size=2.0, a=(0, -5, 0, 10, 10, 4), b=(10, -5, 0, 10, 10, 4)):
    parts = [{"kind": "box", "p0": list(p[:3]), "size": list(p[3:]), "name": nm} for p, nm in zip((a, b), names)]
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True, "dims": {"parts": parts}}
    return mesher.run_mesher(geo, mode, size, 0.3, os.path.join(OUT, tag, mode))


def casting_study(m, **mfg):
    st = model.StructStudy(name="c", type="manufacturing", material=materials.get("Aluminum 6061-T6").to_dict())
    st.conductivity, st.cp, st.alpha, st.t_end, st.n_steps = 167.0, 896.0, 2.36e-5, 60.0, 60
    st.mfg = dict({"process": "casting", "t_pour": 700.0, "t_mould": 20.0, "cast_bodies": [m.bodies[0]]}, **mfg)
    st.body_materials = {str(m.bodies[1]): materials.get("AISI 1020 Steel, hot rolled").to_dict()}
    st.connections = [{"face": int(f), "a": int(a), "b": int(b), "type": "bonded"} for f, a, b in m.interfaces]
    return st


def m16():
    m = two_boxes("M16", ("Casting", "Steel block"))
    st = casting_study(m)
    ok_ = process.issues(st, m)
    st.connections[0]["type"] = "free"
    said = process.issues(st, m)
    offered = list(model.connection_types("manufacturing"))
    report("M16", not ok_ and any("Casting" in i and "Steel block" in i and "Bonded" in i for i in said) and offered == ["bonded"],
           f"connection set to Free: {said or 'nothing said'}; Bonded: {ok_ or 'runs'}; offered in the window: {offered}")


def m17():
    m = two_boxes("M16", ("Plate", "Wall"))
    lib = materials.get("AISI 316 Stainless, annealed").to_dict()

    def said(process_, mech_on, wall, plate=None):
        st = weld_study([[1, 0, 4], [19, 0, 4]], material=dict(wall))
        st.t_end, st.n_steps = 10.0, 100
        st.fixtures = [model.Fixture("fixed", [m.find_face([0, 0, 2])])]
        st.loads = [model.Load("convection", [m.find_face([5, 0, 0])], 10.0, value2=20.0)]
        if plate is not None:
            st.body_materials = {str(m.bodies[0]): dict(plate)}
        st.mfg = dict(st.mfg, process=process_, mech=mech_on, plate_bodies=[m.bodies[0]], layer=2.0, layer_time=2.0,
                      build_dir=[0, 0, 1])
        return " ".join(process.issues(st, m))
    less = {k: v for k, v in lib.items() if k not in ("k_wmk", "cp", "alpha")}
    named = dict(less, name="My steel", t_solidus=1370.0, t_liquidus=1400.0, latent_heat=2.6e5)
    a = said("welding", True, named)
    b = said("welding", False, named)
    rigid = materials.get("Rigid-ish steel (elastic)").to_dict()
    c = said("welding", True, rigid)
    d = said("am", True, lib, plate=rigid)              # a plate that stays elastic is a choice
    e = said("am", True, materials.get("OFHC copper (Johnson-Cook 1983/85)").to_dict(), plate=lib)
    f = said("welding", True, lib)
    ok = (all(w in a for w in ("My steel", "thermal conductivity", "specific heat", "thermal expansion")) and "expansion" not in b
          and "specific heat" in b and "yield strength" in c and not d and "OFHC" in e and "conductivity" in e and not f)
    report("M17", ok, f"missing material values: weld with stress '{a}'; heat only '{b}'; elastic steel in a weld '{c}'; elastic "
           f"build plate '{d or 'runs'}'; copper without thermal data '{e}'; 316 from the library '{f or 'runs'}'")


def m18():
    m = two_boxes("M16", ("Casting", "Mould"))
    st = casting_study(m)
    st.material = materials.get("AISI 304 Stainless, annealed").to_dict()       # solid below 1400, liquid above 1455 degC
    cold = " ".join(process.issues(st, m))
    st.mfg["t_pour"] = 1500.0
    hot_ = " ".join(process.issues(st, m))
    st.material = materials.get("Aluminum 6061-T6").to_dict()
    st.mfg["t_pour"] = 700.0
    alu = " ".join(process.issues(st, m))
    box = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 20, "y": 12, "z": 3}, "scale_to_mm": 1.0}, "tess", 1.0, 0.3,
                            os.path.join(OUT, "M18", "tess"))
    w = weld_study([[-6, 0, 3], [6, 0, 3]])
    w.t_end, w.n_steps, w.t_init = 3.0, 60, 1400.0
    molten = " ".join(process.issues(w, box))
    w.t_init = 200.0
    warm = " ".join(process.issues(w, box))
    report("M18", "700" in cold and "1400" in cold and "1455" in cold and not hot_ and not alu and "1370" in molten and not warm,
           f"304 poured at 700 degC: '{cold or 'runs'}'; at 1500 '{hot_ or 'runs'}'; 6061 at 700 '{alu or 'runs'}'; weld on a part "
           f"at 1400 degC '{molten or 'runs'}', at 200 '{warm or 'runs'}'")


def m19():
    """Two made-up results that agree in everything the verdict looked at until 2026-12-25 and differ in what the window
    shows as a result: the verdict must see it."""
    from solverstudio.modules.structural import solvers as ssv

    def res(name, **kw):
        r = model.StructResult(solver=name, nodes=np.zeros((4, 3)))
        r.mfg = {"process": kw.pop("process"), "probe_xyz": [], "probe_nodes": [], "probe_T": np.zeros((2, 0))}
        for k, v in kw.items():
            if hasattr(r, k):
                setattr(r, k, v)
            else:
                r.mfg[k] = v
        return r

    def status(st, *rs):
        s, _names, rows, _w = ssv.verdict(st, list(rs))
        off = [k for k, _v, sp in rows if sp is not None and sp > ssv.key_tol("manufacturing", k)]
        return s, off
    st = model.StructStudy(name="v", type="manufacturing")
    st.mfg = {"process": "welding", "mech": True}
    u = np.zeros((4, 3))
    u[1, 0] = 0.1
    both = dict(process="welding", Tmax=1700.0, fz_width=4.0, fz_depth=2.0, mech_solver="x", disp=u)
    vm = np.array([10.0, 300.0, 5.0, 1.0])
    a = status(st, res("A", vm=vm, peeq=np.full(4, 0.02), **both), res("B", vm=vm * [1, 0.8, 1, 1], peeq=np.full(4, 0.02), **both))
    b = status(st, res("A", vm=vm, peeq=np.full(4, 0.02), **both), res("B", vm=vm, peeq=np.full(4, 0.026), **both))
    same = status(st, res("A", vm=vm, peeq=np.full(4, 0.02), **both), res("B", vm=vm * 1.01, peeq=np.full(4, 0.0203), **both))
    report("M19", a[0] == "disagree" and b[0] == "disagree" and same[0] == "verified",
           f"largest residual stress 300 and 240 MPa: {a}; largest plastic strain 2.0 and 2.6 %: {b}; 1 % apart: {same}")
    st.mfg = {"process": "casting"}
    t1, t2 = np.array([10.0, 60.0, 30.0, 5.0]), np.array([10.0, 30.0, 60.0, 5.0])
    cast = dict(process="casting", t_total=60.0, still_liquid=0.0)
    c = status(st, res("A", t_solid=t1, last_node=1, last_xyz=[0, 0, 0], **cast), res("B", t_solid=t2, last_node=2,
                                                                                  last_xyz=[9, 0, 0], **cast))
    sym = np.array([10.0, 60.0, 59.9, 5.0])
    d = status(st, res("A", t_solid=sym, last_node=1, last_xyz=[0, 0, 0], **cast), res("B", t_solid=sym[[0, 2, 1, 3]], last_node=2,
                                                                                   last_xyz=[9, 0, 0], **cast))
    part = {k: v for k, v in cast.items() if k not in ("t_total", "still_liquid")}
    e = status(st, res("A", t_solid=t1 * np.nan, still_liquid=0.30, **part), res("B", t_solid=t1 * np.nan, still_liquid=0.40, **part))
    report("M19", c[0] == "disagree" and d[0] == "verified" and e[0] == "disagree",
           f"last point to freeze at two different places, both after 60 s: {c}; the two hot spots of a symmetric casting: {d}; "
           f"30 and 40 % still liquid: {e}")
    st.mfg = {"process": "am"}
    f = status(st, res("A", process="am", temp=np.array([20.0, 300.0, 200.0, 100.0])),
               res("B", process="am", temp=np.array([60.0, 300.0, 200.0, 100.0])))
    report("M19", f[0] == "disagree", f"coldest point of a build 20 and 60 degC, shown as a result: {f}")


def m20():
    """A bar with small elements at one end; the half with the small elements is still liquid: 50 % of the volume."""
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 4, "z": 4}, "scale_to_mm": 1.0,
           "refine": [{"center": [10, 0, 2], "radius": 9.0, "thickness": 1.0, "size": 0.7}]}
    m = mesher.run_mesher(geo, "mesh2", 2.0, 0.3, os.path.join(OUT, "M20", "mesh"))
    st = model.StructStudy(name="m20", type="manufacturing", material=materials.get("Aluminum 6061-T6").to_dict())
    st.mfg = {"process": "casting", "cast_bodies": [m.bodies[0]]}
    liq = m.nodes[:, 0] > 0
    out = process.casting_outputs(st, m, {"t_solid": np.where(liq, np.nan, 5.0), "was_liquid": np.ones(len(liq), bool)})
    report("M20", abs(out["still_liquid"] - 0.5) < 0.04, f"half of a bar still liquid: {out['still_liquid'] * 100:.1f} % (its nodes: "
           f"{liq.mean() * 100:.1f} %) [band 4 % = half an element of 2 mm at the border]")


def m21():
    """6061 (liquid above 652 degC) welded to 316 (liquid above 1400 degC) with a peak temperature falling 100 K per mm from
    1500 degC on the path: 6061 melts to 8.48 mm, 316 to 1.00 mm."""
    m = two_boxes("M21", ("Aluminium", "Steel"), mode="mesh2", size=1.5, a=(0, 0, -4, 20, 12, 4), b=(0, -12, -4, 20, 12, 4))
    st = weld_study([[2, 0, 0], [18, 0, 0]])
    st.body_materials = {str(m.bodies[0]): materials.get("Aluminum 6061-T6").to_dict()}
    r = np.hypot(m.nodes[:, 1], m.nodes[:, 2])
    out = process.weld_outputs(st, m, {"Tpeak": 1500.0 - 100.0 * r})
    ex = (1500.0 - 652.0) / 100.0 + (1500.0 - 1400.0) / 100.0
    report("M21", abs(out["fz_width"] - ex) < 0.05 * ex, f"fusion zone of a weld between aluminium and steel {out['fz_width']:.3f} mm "
           f"wide (exact {ex:.3f} = 8.48 mm in the aluminium + 1.00 mm in the steel) [band 5 %: the edges the border is found on]")


def m22():
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 16, "z": 4}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", 1.5, 0.3, os.path.join(OUT, "M22", "mesh"))
    y = m.nodes[:, 1]
    st = weld_study([[-8, 0, 4], [8, 0, 4]])
    out = process.weld_outputs(st, m, {"Tpeak": np.where(y > 0, 1500.0 - y * 100.0 / 3.0, 1500.0 + y * 100.0)})
    report("M22", abs(out["fz_width"] - 4.0) < 0.05 and not out.get("fz_one_side"), f"a pool that reaches 3 mm to one side and 1 mm "
           f"to the other: {out['fz_width']:.3f} mm wide (exact 4) [band 0.05 mm]")
    st = weld_study([[-8, -8, 4], [8, -8, 4]])
    out = process.weld_outputs(st, m, {"Tpeak": 1500.0 - (y + 8.0) * 50.0})
    report("M22", bool(out.get("fz_one_side")) and abs(out["fz_width"] - 2.0) < 0.05, "a path along the edge of the model (half a "
           f"weld): reaches {out['fz_width']:.3f} mm (exact 2), said to be one side: {out.get('fz_one_side', 'no')}")


def m23():
    """Both solvers take the same steps by the same rule and agree on a wrong answer when the steps are too long: a weld of
    2.4 s in a process of 600 s with the 60 steps a study starts with passed in a quarter of one step."""
    import re
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 12, "z": 3}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "M23", "tess"))
    st = weld_study([[-6, 0, 3], [6, 0, 3]])
    st.t_end, st.n_steps = 600.0, 10
    st.fixtures = [model.Fixture("fixed", [m.find_face([-10, 0, 1.5])])]
    st.mfg.update(mech=True, mech_steps=4)

    def said():
        return " ".join(process.issues(st, m))
    first = said()
    n = re.search(r"at least (\d+) time steps", first)
    k = re.search(r"at least (\d+) load steps", first)
    one_less = after = "(no number given)"
    if n and k:
        st.n_steps, st.mfg["mech_steps"] = int(n.group(1)) - 1, int(k.group(1))
        one_less = said()
        st.n_steps += 1
        after = said()
    report("M23", bool(n and k) and "time steps" in one_less and not after, f"10 steps for 2.4 s of welding and 600 s of cooling: "
           f"'{first or 'runs'}'; with one step less than asked for: '{one_less or 'runs'}'; with the steps asked for: "
           f"'{after or 'runs'}'")
    am, plate = am_bar("M24", size=1.0)
    st = model.StructStudy(name="m23", type="manufacturing", material=metal("M23", 7800, 30, 500, 2e5, 1400), quadratic=True)
    st.t_end, st.n_steps = 600.0, 5
    st.loads = [model.Load("convection", [am.find_face([0, 0, -10])], 10.0, value2=20.0)]
    st.mfg = {"process": "am", "plate_bodies": plate, "layer": 1.0, "layer_time": 1.0, "t_dep": 1300.0, "build_dir": [0, 0, 1]}
    first = " ".join(process.issues(st, am))
    n = re.search(r"at least (\d+) time steps", first)
    st.n_steps = int(n.group(1)) if n else st.n_steps
    after = " ".join(process.issues(st, am)) if n else "(no number given)"
    t = process.time_grid(st, 60, 4)[0]
    report("M23", bool(n) and not after and all(np.abs(t - d).min() < 1e-9 for d in (1.0, 2.0, 3.0)), f"4 layers of 1 s and 596 s of "
           f"cooling in 5 time steps: '{first or 'runs'}'; with those: '{after or 'runs'}', a step ends at every layer's time")


def m24():
    m, plate = am_bar("M24", size=1.0)
    st = model.StructStudy(name="m24", type="manufacturing", material=metal("M24", 7800, 30, 500, 2e5, 1400), quadratic=True)
    st.t_end, st.n_steps = 40.0, 160
    st.loads = [model.Load("convection", [m.find_face([0, 0, -10])], 10.0, value2=20.0)]
    said = {}
    for layer in (0.1, 1.0):
        st.mfg = {"process": "am", "plate_bodies": plate, "layer": layer, "layer_time": 1.0, "t_dep": 1300.0, "build_dir": [0, 0, 1]}
        try:
            process.prepare_heat(st, m, os.path.join(OUT, "M24", f"job{layer:g}"))
            said[layer] = ""
        except ValueError as e:
            said[layer] = str(e)
    report("M24", "layers have no element" in said[0.1] and "0.1 mm" in said[0.1] and not said[1.0],
           f"a 4 mm wall in 40 layers of 0.1 mm on 1 mm elements: '{said[0.1] or 'runs'}'; in 4 layers of 1 mm: "
           f"'{said[1.0] or 'runs'}'")


def m25():
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 12, "z": 3}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "M25", "tess"))
    lo, xm, ym = m.find_face([0, 0, 0]), m.find_face([-10, 0, 1.5]), m.find_face([0, -6, 1.5])
    F = model.Fixture

    def said(*fx, mesh=m):
        st = weld_study([[-6, 0, 3], [6, 0, 3]])
        st.t_end, st.n_steps, st.fixtures = 3.0, 60, list(fx)
        st.mfg["mech"] = True
        return " ".join(process.issues(st, mesh))
    a, b, c = said(F("fix_z", [lo])), said(F("roller", [lo]), F("roller", [xm])), said(F("fix_x", [xm]), F("fix_y", [xm]), F("fix_z", [xm]))
    d, e = said(F("roller", [lo]), F("roller", [xm]), F("roller", [ym])), said(F("fixed", [xm]))
    report("M25", all(w in a for w in ("slide along X", "slide along Y", "turn about Z")) and "slide along Y" in b and "along X" not in b
           and not c and not d and not e, f"Fixed Z under the plate only: '{a or 'runs'}'; rollers under and at one end: '{b or 'runs'}'; "
           f"X, Y and Z fixed on one face: '{c or 'runs'}'; three rollers: '{d or 'runs'}'; one face fixed: '{e or 'runs'}'")
    apart = two_boxes("M25b", ("Plate", "Loose piece"), a=(-10, -6, 0, 20, 12, 3), b=(12, -6, 0, 5, 12, 3))
    f = said(F("fixed", [apart.find_face([-10, 0, 1.5])]), mesh=apart)
    report("M25", "Loose piece" in f and "'Plate'" not in f, f"a second part that touches nothing: '{f or 'runs'}'")


def m26():
    st = model.StructStudy(name="c", type="manufacturing")
    st.mfg = {"process": "casting"}
    want = [(["Part", "Metal mould"], [1]), (["Cast iron mould", "Part"], [2]), (["Metal die", "Body 2"], [2]),
            (["Sand casting", "Sand mould"], [1]), (["Die casting", "Steel die"], [1]), (["Molten metal", "Mold"], [1])]
    got = [process.cast_bodies(st, _Mesh(n)) for n, _w in want]
    report("M26", got == [w for _n, w in want], "casting found by name: " + "; ".join(f"{n} -> {n[g[0] - 1]}" for (n, _w), g in
                                                                                 zip(want, got)))


def m29():
    """The equivalent convection of radiation, 0.8 sigma (T^4 - T0^4) / (T - T0) with sigma = 5.670374e-8 W/(m2 K4) and
    T0 = 20 degC, against the numbers the Process panel prints; and the sentences that name what is left out."""
    import re
    src = open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "solverstudio", "gui", "mfg_gui.py"),
               encoding="utf-8").read()
    txt = re.sub(r'"\s*\n\s*"', "", src)                 # the pieces of the sentences joined
    num = re.search(r"add (\d+) W/m²K at 200 °C, (\d+) at 500 °C, (\d+) at 1000 °C, (\d+) at 1400 °C", txt)
    ex = [0.8 * 5.670374e-8 * ((t + 273.15) ** 4 - 293.15 ** 4) / (t - 20.0) for t in (200, 500, 1000, 1400)]
    ok = bool(num) and all(abs(int(a) - b) < 0.6 for a, b in zip(num.groups(), ex))
    miss = [w for w in ("Not in the model", "cutting the part off its plate", "usual efficiencies: TIG", "conductivity and specific heat stay")
            if w not in txt]
    report("M29", ok and not miss, f"radiation as a convection coefficient in the window: {num.groups() if num else 'not there'} (formula "
           + ", ".join(f"{v:.1f}" for v in ex) + f"); sentences missing: {miss or 'none'}")


def m30():
    """300 W for 20 mm at 5 mm/s = 1200 J into an insulated block of 24 x 16 x 6 mm: its mean temperature rises by 1200 /
    (8000 x 500 x 2304e-9) = 130.21 K, whatever the path. The source starts after 0.3 s and stops 2.7 s before the end of the
    process; front 3 mm with 0.6 of the heat, rear 6 mm with 1.4. Limit 0.5 %: both solvers scale the source to its power and
    lump the heat at the nodes, so only the time steps can lose or add any. (Until 2026-12-25: +4 %, the full power for every
    step the source was on for a part of.)"""
    geo = {"kind": "box", "path": "", "dims": {"x": 24, "y": 16, "z": 6}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", 3.0, 0.3, os.path.join(OUT, "M30", "mesh"))
    st = weld_study([[-8, -4, 6], [4, -4, 6], [4, 4, 6]], material=plain("M30", 8000.0, 15.0, 500.0))
    st.conductivity, st.cp, st.quadratic, st.t_end, st.n_steps = 15.0, 500.0, True, 7.0, 37
    st.mfg.update(power=300.0, t_weld0=0.3)
    st.loads = []
    T4 = process.linear_parts(m)[0]
    X = m.nodes[T4]
    vol = np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6.0
    ex = 300.0 * 4.0 / (8000.0 * 500.0 * 24 * 16 * 6 * 1e-9)
    for n in heat_solvers():
        r = process.run(n, st, m, os.path.join(OUT, "M30", n))
        rise = float((np.asarray(r.temp)[T4].mean(axis=1) * vol).sum() / vol.sum()) - 20.0
        report("M30", abs(rise / ex - 1) < 0.005, f"{n}: mean temperature rise of an insulated block {rise:.3f} K (power x time "
               f"{ex:.3f}, {(rise / ex - 1) * 100:+.2f} %) [band 0.5 %]")


def m31():
    m = _Mesh(["Casting"])
    st = model.StructStudy(name="r", type="manufacturing", material=materials.get("AISI 316 Stainless, annealed").to_dict())
    st.mfg = {"process": "casting"}
    t = np.linspace(0.0, 100.0, 51)
    few = " ".join(process.remarks(st, m, {"t_total": 6.0, "probe_t": t}))
    many = " ".join(process.remarks(st, m, {"t_total": 90.0, "probe_t": t}))
    st.mfg = {"process": "welding", "mech": True}
    hot_ = " ".join(process.remarks(st, m, {"T_left": 810.0}))
    cold = " ".join(process.remarks(st, m, {"T_left": 24.0}))
    report("M31", "only 3 time steps" in few and "only" not in many and "810" in hot_ and "not cold" in hot_ and "not cold" not in cold,
           f"solid after 6 s with steps of 2 s: '{few or 'nothing said'}'; after 90 s: '{many or 'nothing said'}'; stress asked for "
           f"while the part is at 810 degC: '{hot_[:150]}'")


def m32():
    import re
    from solverstudio.modules.structural import convergence, solvers as ssv
    geo = {"kind": "box", "path": "", "dims": {"x": 40, "y": 20, "z": 6}, "scale_to_mm": 1.0}
    st = weld_study([[-12, 0, 6], [12, 0, 6]])
    st.mfg.update(a=3.0, b=3.0, cf=3.0, cr=4.0, path_size=1.5)
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "M32", "tess"))
    m = mesher.run_mesher(process.effective(st, geo)[1], "mesh2", 5.0, 0.3, os.path.join(OUT, "M32", "mesh"))
    cen = m.nodes[m.tets[:, :4]].mean(1)
    x = np.clip(cen[:, 0], -12, 12)
    near = int((np.hypot(np.hypot(cen[:, 0] - x, cen[:, 1]), cen[:, 2] - 6) < 8.0).sum())
    n = process.weld_elements(st, tess)
    report("M32", 0.6 < n / near < 1.4, f"elements along a weld path, counted before the mesh is made {n:.0f}, in the mesh {near} "
           "[a rough count: within 40 %; it is there to stop a mesh ten times too large]")
    plate = mesher.run_mesher(dict(geo, dims={"x": 260, "y": 80, "z": 10}), "tess", 10.0, 0.3, os.path.join(OUT, "M32", "plate"))
    st = weld_study([[-120, -40, 10], [120, -40, 10]])
    st.t_end, st.n_steps = 300.0, 2000
    st.fixtures = [model.Fixture("fixed", [plate.find_face([-130, 0, 5])])]
    st.mfg.update(speed=1.0, mech=True, mech_steps=400)
    first = " ".join(process.issues(st, plate))
    s = re.search(r"Set elements of ([\d.]+) mm", first)
    st.mfg["path_size"] = float(s.group(1)) if s else 0.0
    after = " ".join(process.issues(st, plate)) if s else "(no size given)"
    said = [" ".join(process.remarks(st, plate, {"Tmax": 100.0, "T_left": 20.0}))]
    st.mfg["path_size"] = 0.0
    said.append(" ".join(process.remarks(st, plate, {"Tmax": 100.0, "T_left": 20.0})))
    report("M32", bool(s) and "too many" in first and not after and "less accurate" in said[0] and "less accurate" not in said[1],
           f"240 mm of weld on half a plate of 10 mm: '{first or 'runs'}'; with that size: '{after or 'runs'}' and under the results: "
           f"'{said[0][:170]}'")
    got = []
    keep = mesher.run_mesher, ssv.run, ssv.available_for
    try:
        mesher.run_mesher = lambda g, mode, size, *_a, **_k: (got.append((size, min(r["size"] for r in g["refine"]))), m)[1]
        ssv.run = lambda *_a, **_k: model.StructResult(solver="none", nodes=m.nodes)
        ssv.available_for = lambda _s: ["scikit-fem"]
        convergence.check(weld_study([[-12, 0, 6], [12, 0, 6]]), geo, os.path.join(OUT, "M32", "check"), 5.0)
    finally:
        mesher.run_mesher, ssv.run, ssv.available_for = keep
    r = [a / b for a, b in zip([q[1] for q in got], [q[1] for q in got[1:]])]
    report("M32", len(got) == 3 and all(abs(v - 1.5) < 1e-6 for v in r), "the window's mesh check: elements of the part / along the path "
           + ", ".join(f"{a:.2f} / {b:.2f} mm" for a, b in got))


CASES = {"M1": m1, "M3": m3, "M4": m4, "M6": m6, "M7": m7, "M8": m8, "M9": m9, "M10": m10, "M11": m11, "M14": m14,
         "M15": m15, "M16": m16, "M17": m17, "M18": m18, "M19": m19, "M20": m20, "M21": m21, "M22": m22, "M23": m23,
         "M24": m24, "M25": m25, "M26": m26, "M27": m27, "M28": m28, "M29": m29, "M30": m30, "M31": m31, "M32": m32}


def main(args):
    which = [a for a in args if a in CASES] or list(CASES)
    for c in which:
        try:
            CASES[c]()
        except Exception as e:  # noqa: BLE001 - one broken case must not hide the others
            report(c, False, f"stopped: {type(e).__name__}: {e}")
    print("ALL PASS" if not BAD else f"SOME FAIL: {sorted(set(BAD))}")
    return 0 if not BAD else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
