"""What stands behind the word VERIFIED in a structural study: whole fields are compared, not only their largest value.

model.key_outputs gives single numbers: the largest movement, the size of the reaction. Until 2026-12-25 solvers.verdict
compared nothing else. A movement to the wrong side, one wrong part of an assembly, a wrong mode shape, a solver that
handed back another solver's numbers, every stress and every factor of safety passed as VERIFIED (tests/check_verdict.py).
Now the difference of a number is the largest difference of its whole field, the stress and the factor of safety have rows
of their own, and what is not compared is said under the banner (verdict_text.py).

Limits and their reasons, written down before the first run of the test. A failing test is no reason to change one.
  study tolerance (solvers.TOL, reasons in verdict_text.TOL_WHY)  also holds for the movement at every point, of every body
      and in every direction, for the reaction with its direction, for temperatures and potentials at every corner of the
      mesh and for the whole curve of a harmonic sweep.
  FLOOR 5 %   a body or a direction that moves less than a twentieth of the largest movement is judged on that twentieth:
      it changes the total movement by 0.1 % at most (sqrt(1 + 0.05^2)). A factor of two is still seen down to 1/1000.
  STRESS 5 %  largest von Mises stress of each body and the factor of safety. The solvers share the mesh and (static,
      contact, thermal stress, dynamics) the way stress is read from the movement, so also at a sharp corner, where the
      true stress is infinite, they must get the same number on the same mesh. The 5 % were set when scikit-fem still
      worked on flat facets: at the default 12 elements per circle a chord cuts the radius by 1 - cos(15 deg) = 3.4 %;
      with the 2 % of the movement that makes 5 %. Since 2026-12-28 it follows the curved edges as the others do, and
      FEniCSx solves bricks with the 20-node element of CalculiX: the limit now has room to spare and stays.
  Fair at a sharp corner: where the stresses of two solvers differ by more than that, but by less than the elements that
      meet at the spot differ among themselves IN BOTH solvers, the mesh is at fault and not a solver (both differences
      on the same stress, the larger of the two solvers': on its own small stress a spot excuses anything). The result is then
      "partly cross-checked", the place is named and the user is told not to use that stress. Anything larger is a
      disagreement. (Both: a solver that is wrong at one point has a rough field there and would excuse itself.)
  PLACE 1/2   where every solver reads the stress in its own way (nonlinear, creep, shells) the largest values are
      compared, and where one has its largest stress another must have at least half of it: the mean over an element in
      which the stress falls from the peak to zero is half the peak.
  SHAPE 10 %  mode shapes: what is left of a shape after the best fit by the other solver's modes of the same frequency,
      at any point, as a share of its largest movement. Two modes mix by about (the solvers' difference) / (the distance
      of the modes), so modes closer than ten times that difference, or closer than the study's own tolerance, are taken
      as one group; what is left is then at most a tenth. (The usual measure, the modal assurance criterion
      |a.b|^2 / (a.a b.b) - e.g. K. Huang et al., arXiv 2509.16214, eq. 35 - would let one wrong part of an assembly pass.
      Repeated modes as one space: P. Yu et al., arXiv 1804.03191, eq. 39.)
  SPAN        temperatures and potentials are judged on the span between the lowest and the highest one, given or
      computed, at least 1 K: 0 degC and 0 V are arbitrary. A single number is judged on its own value when that is the
      smaller of the two, as before. (Until 2026-12-25 1 % of 1000 degC = 10 K was allowed where the whole part spans 5 K,
      and round-off at 0 degC was called a disagreement.)
  LATE 1 %    movements over time and over frequency: the same value may come 1 % earlier or later (and one saved step):
      the frequencies of a frequency study may differ by as much, and a frequency 1 % lower is the same curve stretched
      by 1 %.
  BALANCE 2 % the supports must carry the load the user typed, all solvers together or not: the one check here that needs
      no second solver. The sum of the nodal forces is exact on any mesh (tests/bench_reaction.py: 2e-5); weight and
      pressure depend on how curved faces are described, so the static tolerance.
"""
from __future__ import annotations

import math

import numpy as np

FLOOR, STRESS, PLACE, SHAPE, LATE, BALANCE = 0.05, 0.05, 0.5, 0.10, 0.01, 0.02
SPAN_MIN = 1.0                                       # K
VM, FOS = "max von Mises stress (MPa)", "smallest factor of safety on yield"
VM_DYN = "max von Mises stress at the largest movement (MPa)"
FOS_DYN = "smallest factor of safety on yield at that moment"
SHAPES, CARRIED = "mode shapes: difference at the worst point (%)", "applied load found at the supports (%)"
VOLT, VOLT_I = "potential range (V)", "voltage across the part (V)"
ROW_TOL = {VM: STRESS, FOS: STRESS, VM_DYN: STRESS, FOS_DYN: STRESS, SHAPES: SHAPE, CARRIED: BALANCE}
READ = ("static", "contact", "thermal_stress")       # rows VM and FOS: the program reads the stress from the movement
SHARED_STRESS = READ + ("fatigue", "harmonic", "dynamic")
OWN_STRESS = ("nonlinear", "creep", "shell", "shock")
MOVES = READ + ("nonlinear", "fatigue", "creep", "shock", "piezo")
MODES = ("frequency", "buckling", "acoustic", "shell")
FIELDS = MOVES + MODES + ("harmonic", "dynamic", "thermal", "electric", "acoustic_harm")
NAN = "values that are not numbers"


# ------------------------------------------------------------------ one result, right after its solver (solvers.run)
def _cells(mesh):
    """(elements, body of each element, corners per element)"""
    if getattr(mesh, "is_hex", False):
        return mesh.hexes, mesh.hex_body, 8
    return mesh.tets, mesh.tet_body, 4


def _sets(mesh):
    """[(body name, nodes the movement is compared at, corner nodes)], worked out once per mesh. Temperatures are compared
    at corners only: they lie on the true surface for every solver, the middle of a curved edge does not for one that
    works on straight edges."""
    if "_compare" not in mesh.__dict__:
        cells, body, n = _cells(mesh)
        names = dict(zip(mesh.bodies, mesh.body_names))
        tags = [int(b) for b in np.unique(body)]
        out = []
        for b in tags:
            mine = cells[body == b]
            corner = np.unique(mine[:, :n])
            out.append((names.get(b, f"body {b}") if len(tags) > 1 else "",
                        corner if n == 8 else np.unique(mine), corner))
        mesh._compare = out
    return mesh._compare


def _largest_frame(r):
    k = np.argmax([np.sqrt((np.asarray(f, float) ** 2).sum(axis=1).max()) for f in r.frames])
    return np.asarray(r.frames[int(k)], float)


def _shown_stress(study, mesh, r):
    """(von Mises, yield strength or None, movement it was read from or None) at every node, as the window draws them."""
    from . import stress
    kind, shape = study.type, (len(mesh.nodes),)
    own = np.asarray(r.vm, float) if r.vm is not None and np.shape(r.vm) == shape else None
    if kind == "dynamic":
        if r.frames is None:
            return None
        u = _largest_frame(r)
        return stress.study_stress(study, mesh, u) + (u,)
    if kind not in READ:
        return None if own is None else (own, None, r.disp if kind in ("fatigue", "harmonic", "nonlinear") else None)
    if r.disp is None:
        return None
    from .solvers import without_stale_ortho
    o, C = without_stale_ortho(study).ortho, None
    if (o or {}).get("layup"):
        from . import laminate
        return laminate.nodal_von_mises(mesh, r.disp, o), None, None
    if o:
        from .ortho import C_tensor
        C = C_tensor(o)
    vm, sy = stress.study_stress(study, mesh, r.disp, temp=r.temp if kind == "thermal_stress" else None, C=C)
    if r.coupling and own is not None:
        vm = own                                     # two-way coupled: the solver's own, with E(T) and alpha(T)
    return vm, (None if o else sy), r.disp           # (a yield strength means nothing for a composite)


def _peaks(study, mesh, v):
    """Per body: its largest value, where, and the elements that meet there."""
    from .model import body_material
    cells, body, _n = _cells(mesh)
    if study.type == "shell":                        # (CalculiX gives no stress in triangles)
        v = np.where(np.isfinite(v), v, -1.0)
        if v.max() < 0:
            return []
    out = []
    for tag, (name, _m, _c) in zip(np.unique(body), _sets(mesh)):
        mine = cells[body == tag]
        nodes = np.unique(mine)
        if not np.isfinite(v[nodes]).all():
            out.append({"name": name, "value": math.nan})
            continue
        k = int(nodes[np.argmax(v[nodes])])
        conn = mine[(mine == k).any(axis=1)]
        ids, local = np.unique(conn, return_inverse=True)
        nu = body_material(study, tag).get("nu")
        more = {"nu": min(0.3 if nu is None else float(nu), 0.49),
                "ref": mesh.hex_ref if getattr(mesh, "is_hex", False) else None}
        out.append({"name": name, "value": float(v[k]), "node": k, "at": mesh.nodes[k].tolist(), "ring": ids,
                    "X": mesh.nodes[ids], "conn": local.reshape(conn.shape), "mid": int(np.searchsorted(ids, k)), **more})
        if len(conn) == 1:                           # a corner of the part: its neighbours tell what the mesh costs
            out[-1]["near"] = [_meet(mesh, mine, int(c), more) for c in conn[0][:_n]
                               if (mine == c).any(axis=1).sum() > 1]
    return out


def _meet(mesh, mine, k, more):
    """The elements that meet at node k, as in _peaks."""
    conn = mine[(mine == k).any(axis=1)]
    ids, local = np.unique(conn, return_inverse=True)
    return {"ring": ids, "X": mesh.nodes[ids], "conn": local.reshape(conn.shape), "mid": int(np.searchsorted(ids, k)), **more}


def _apart(p, disp):
    """How far the elements that meet at a peak disagree about its stress: the largest difference from their mean, relative
    to it (as fatigue.spot_error, for one body's elements and for bricks too). It falls with a finer mesh, except at a
    sharp corner. Where a single element meets (a corner of the part, usual with bricks) nothing can disagree; until
    2026-12-28 that counted as no error at all. There it is the largest such difference at the element's other corners."""
    mean, off = _spread(p, disp)
    return off / max(mean, 1e-300)


def _spread(p, disp):
    mean, off = _jump(p, disp)
    return mean, max([off] + [_jump(q, disp)[1] for q in p.get("near", ())])


def _excuse(p, u, w):
    """What the mesh explains of the difference of two movements' stresses at one spot: the smaller of their differences
    between elements, on the larger of their stresses there. Until 2026-12-28 each was taken on its own stress: where one
    solver had 116 MPa and the other 13.7 the second one's elements differed by more than 13.7 MPa among themselves, and
    that excused a factor of eight."""
    (a, da), (b, db) = _spread(p, u), _spread(p, w)
    return min(da, db) / max(a, b, 1e-300)


def _jump(p, disp):
    """(size of the mean stress of the elements that meet there, largest difference from it), for E = 1."""
    from . import stress
    from .fatigue import _size
    u, S = np.asarray(disp, float)[p["ring"]], []
    for t in p["conn"]:
        one = np.arange(len(t))[None]
        s = stress.nodal_stress(p["X"][t], one, u[t], 1.0, p["nu"]) if p["ref"] is None else \
            stress.nodal_stress_hex(p["X"][t], one, p["ref"], u[t], 1.0, p["nu"])
        S.append(s[0][int(np.flatnonzero(t == p["mid"])[0])])
    S = np.array(S)
    return float(_size(S.mean(axis=0))), float(_size(S - S.mean(axis=0)).max())


def _held(study, mesh, vm, peak):
    """Whether the largest stress sits at the edge of a fixture, and the largest one away from it (as fatigue.weak_spot)."""
    from scipy.spatial import cKDTree
    from .fatigue import clamped
    X = mesh.nodes
    held, reach = clamped(study, mesh)
    if not len(held):
        return {}
    edge = float(np.median(np.linalg.norm(peak["X"] - X[peak["node"]], axis=1)))
    dist = cKDTree(X[held]).query(X)[0]
    if dist[peak["node"]] > 2.0 * edge:
        return {}
    reach = max(4.0 * edge, min(reach, 0.1 * float(np.linalg.norm(X.max(0) - X.min(0)))))
    used = np.unique(_cells(mesh)[0])
    far = used[dist[used] > reach]
    if not len(far):
        return {"held": True}
    k = int(far[np.argmax(vm[far])])
    return {"held": True, "reach": reach, "far": float(vm[k]), "far_at": X[k].tolist()}


def _volumes(mesh):
    """Volume of every tetrahedron, curved edges included (4-point rule on the 10-node shape)."""
    from .stress import _DN4, _dN10
    X = mesh.nodes[mesh.tets]
    if mesh.tets.shape[1] == 4:
        return np.abs(np.linalg.det(np.einsum("mia,ib->mab", X, _DN4))) / 6.0
    a, b = 0.1381966011250105, 0.5854101966249685
    return sum(np.abs(np.linalg.det(np.einsum("mia,ib->mab", X, _dN10(*p)))) for p in
               ((a, a, a), (b, a, a), (a, b, a), (a, a, b))) / 24.0


def applied(study, mesh):
    """Sum of the loads the user typed (N, a vector), or None where it cannot be said."""
    kinds = {l.kind for l in study.loads}
    if kinds - {"force"} and (getattr(mesh, "is_hex", False) or
                              study.type == "nonlinear" and (study.nlgeom or study.hyper)):
        return None                                  # (in a large deflection a pressure turns with its face)
    F = np.zeros(3)
    for l in study.loads:
        d = np.asarray(l.direction, float)
        d = d / (np.linalg.norm(d) or 1.0)
        if l.kind == "force":
            F += l.value * d
        elif l.kind in ("pressure", "pressure_field"):
            from .common import face_tri6
            from ...core.mesher import tri6_integrals
            faces = tuple(l.faces)
            kept = mesh.__dict__.setdefault("_tri6", {})
            if faces not in kept:
                kept[faces] = face_tri6(mesh, faces)
            t = kept[faces]
            p = np.full(len(mesh.nodes), float(l.value))
            if l.kind == "pressure_field":
                if len(study.pfield) != len(p):
                    return None
                p = p * np.asarray(study.pfield, float)
            F -= (tri6_integrals(mesh.nodes, t, normal=True) * p[t][:, :, None]).sum(axis=(0, 1))
        elif l.kind == "gravity":
            from .model import element_materials
            from .ortho import with_density
            from .solvers import without_stale_ortho
            rho = element_materials(with_density(without_stale_ortho(study)), mesh)["rho"]
            F += float((rho * _volumes(mesh)).sum()) * l.value * 1000.0 * d
    return F


def prepare(study, mesh, r):
    """Puts on a result (r.check) what the verdict needs besides its fields. A failure here never loses a run: the window
    then says that the stress was not compared."""
    kind = study.type
    if kind not in FIELDS or not len(getattr(mesh, "tets", ())) and not getattr(mesh, "is_hex", False):
        return
    c = r.check = {"sets": _sets(mesh)}
    try:
        got = _shown_stress(study, mesh, r) if kind in SHARED_STRESS + OWN_STRESS else None
        if got is not None:
            vm, sy, u = got
            c.update(vm=np.asarray(vm, np.float32), vm_max=float(np.max(vm)), peaks=_peaks(study, mesh, vm), u=u,
                     own=kind in OWN_STRESS or bool(r.coupling))
            if np.isfinite(vm).all():
                ok = (sy > 0) & (vm > 0) if sy is not None else np.zeros(1, bool)
                if ok.any():
                    c["fos"] = float((sy[ok] / vm[ok]).min())
                if kind in READ + ("nonlinear", "dynamic") and c["peaks"]:
                    top = max(c["peaks"], key=lambda p: p["value"])
                    c["top"] = {"at": top["at"], "body": top["name"], "apart": _apart(top, u) if u is not None else 0.0,
                                **_held(study, mesh, vm, top)}
    except Exception as e:  # noqa: BLE001
        c["stress_error"] = f"{type(e).__name__}: {e}"
    if kind in READ + ("fatigue", "nonlinear") and not study.crack and study.fixtures:
        try:                                         # (half a cracked part: its other half is a support of its own)
            c["load"] = applied(study, mesh)
        except Exception:  # noqa: BLE001 - this check is left out then
            pass


def outputs(study, r) -> dict:
    """Rows of the verdict that model.key_outputs does not have. (Kept apart from it: the design study offers its names as
    targets, and a largest stress is a poor target.)"""
    c, out = getattr(r, "check", None) or {}, {}
    if study.type in READ + ("nonlinear", "dynamic") and "vm_max" in c:
        vm, fos = (VM_DYN, FOS_DYN) if study.type == "dynamic" else (VM, FOS)
        out[vm] = c["vm_max"]
        if "fos" in c:
            out[fos] = c["fos"]
    if study.type == "creep" and getattr(r, "vm0", None) is not None:
        out["max von Mises stress at the start (MPa)"] = float(np.max(r.vm0))
    if study.type == "thermal_stress" and r.volt is not None and not any(l.kind == "current" for l in study.loads):
        out[VOLT] = float(np.max(r.volt) - np.min(r.volt))
    F, R = c.get("load"), getattr(r, "reaction", None)
    if F is not None and R is not None and np.linalg.norm(F) > 1e-3 * (getattr(r, "load_scale", None) or 0.0) > 0:
        out[CARRIED] = float(-100.0 * np.dot(np.asarray(R, float), F) / np.dot(F, F))
    return out


# ------------------------------------------------------------------ two solvers side by side
def _finite(a):
    return bool(np.isfinite(a).all())


def _worse(old, new):
    """The one that weighs more: a disagreement before what the mesh leaves open, then the larger."""
    if old is None or new is None:
        return old or new
    # (a small difference elsewhere is no disagreement: until 2026-12-27 one of 0.15 % in the next body hid a sharp corner)
    a, b = ((1 if g.get("soft") else 2 if g["gap"] > STRESS else 0, g["gap"]) for g in (old, new))
    return new if b > a or not math.isfinite(new["gap"]) else old


def _vector(A, B, sets):
    """Largest difference of two movements at any node: of the whole body, and in every direction on that one's scale."""
    if np.shape(A) != np.shape(B):
        return {"gap": math.inf, "why": "another number of points"}
    pairs = [(name, nodes, np.asarray(A[nodes], float), np.asarray(B[nodes], float)) for name, nodes, _c in sets]
    if not all(_finite(a) and _finite(b) for _n, _i, a, b in pairs):
        return {"gap": math.inf, "why": NAN}
    size = [max(np.linalg.norm(a, axis=1).max(), np.linalg.norm(b, axis=1).max()) for _n, _i, a, b in pairs]
    whole = float(max(size, default=0.0))
    best = {"gap": 0.0}
    for (name, nodes, a, b), own in zip(pairs, size):
        d = np.abs(a - b)
        for ax in (None, 0, 1, 2):
            e = np.linalg.norm(d, axis=1) if ax is None else d[:, ax]
            k = int(np.argmax(e))
            on = max(own if ax is None else max(np.abs(a[:, ax]).max(), np.abs(b[:, ax]).max()), FLOOR * whole)
            if on > 0:
                best = _worse(best, {"gap": float(e[k] / on), "node": int(nodes[k]), "body": name, "axis": ax})
    return best


def _level(A, B, sets, wide):
    """Largest difference of two temperature or potential fields (one, or one per moment) at any corner, on the span."""
    if np.shape(A) != np.shape(B):
        return {"gap": math.inf, "why": "another number of points"}
    ids, d = np.unique(np.concatenate([s[2] for s in sets])), None
    for a, b in ([(A, B)] if np.ndim(A) == 1 else zip(A, B)):
        a, b = np.asarray(a[ids], float), np.asarray(b[ids], float)
        if not (_finite(a) and _finite(b)):
            return {"gap": math.inf, "why": NAN}
        d = np.abs(a - b) if d is None else np.maximum(d, np.abs(a - b))
    k = int(np.argmax(d))
    return {"gap": float(d[k] / wide), "node": int(ids[k]), "body": next((s[0] for s in sets if ids[k] in s[2]), "")}


def span(study, results):
    """Lowest to highest temperature (potential) of the study, given or computed: what its differences are judged on."""
    v = [l.value2 if l.kind == "convection" else l.value for l in study.loads
         if l.kind in ("temperature", "voltage", "convection")]
    if study.type == "thermal" and study.transient:
        v.append(study.t_init)
    if study.type == "thermal_stress":
        v.append(study.t_ref)
    heat = study.type in ("thermal", "thermal_stress")
    for r in results:
        for a in [getattr(r, "temp", None)] + (list(r.frames) if heat and getattr(r, "frames", None) is not None else []):
            if a is not None and np.isfinite(a).any():
                v += [float(np.nanmin(a)), float(np.nanmax(a))]
    v = [float(x) for x in v if x is not None and math.isfinite(x)]
    return max(max(v) - min(v) if v else 0.0, SPAN_MIN if heat else 1e-300)


def hot_stress(study, results):
    """E alpha dT (MPa), the stress of a part that is held while its temperature changes by the most it does here; 0 for
    other studies. The solvers work out a thermal stress as the difference of two strains of this size: a part that
    expands freely has none, and what is left is round-off. It is judged on the FLOOR of this stress, as a movement is."""
    if study.type != "thermal_stress":
        return 0.0
    dT = [float(np.nanmax(np.abs(np.asarray(r.temp, float) - study.t_ref))) for r in results
          if getattr(r, "temp", None) is not None and np.isfinite(r.temp).any()]
    from .model import body_expansion, body_material
    tags = {0} | {int(b) for b in (getattr(study, "body_materials", None) or {})}
    mats = [body_material(study, b) for b in tags]
    return max((float(m["E"]) * 1000.0 * abs(body_expansion(study, m)) for m in mats), default=0.0) * max(dT, default=0.0)


def ref_of(study, row, ref, wide, hot=0.0):
    """The size a single number's difference is judged on (SPAN above); `ref`: its own size."""
    if study.type in ("thermal", "thermal_stress") and "temperature" in row or \
            study.type == "electric" and "potential" in row:
        return min(wide, max(ref, FLOOR * wide))
    if row == VM:
        return max(ref, FLOOR * hot)
    return ref


def _curve(x, a, y, b):
    """Largest distance of curve a(x) from curve b(y) when b may come LATE earlier or later, and one of its own steps."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    lo = np.maximum(np.searchsorted(y, x * (1 - LATE), side="right") - 2, 0)
    hi = np.minimum(np.searchsorted(y, x * (1 + LATE), side="left") + 1, len(y) - 1)
    return max((max(0.0, a[i] - b[l:h + 1].max(), b[l:h + 1].min() - a[i]) for i, (l, h) in enumerate(zip(lo, hi))),
               default=0.0)


def _curves(x, a, y, b):
    """The same both ways, on the largest value of the two."""
    if not (_finite(a) and _finite(b)):
        return {"gap": math.inf, "why": NAN}
    top = max(float(np.abs(a).max()), float(np.abs(b).max())) or 1.0
    return {"gap": max(_curve(x, a, y, b), _curve(y, b, x, a)) / top, "curve": True}


def _over_time(A, B, sets):
    """Two dynamics results: the probe's whole history, and the shape at the moment of the largest movement."""
    a, b = np.asarray(A.hist_u, float), np.asarray(B.hist_u, float)
    best, top = None, max(np.abs(np.nan_to_num(a)).max(), np.abs(np.nan_to_num(b)).max()) or 1.0
    for i in range(3):
        g = _curves(A.hist_t, a[:, i], B.hist_t, b[:, i])
        mine = max(np.abs(np.nan_to_num(a[:, i])).max(), np.abs(np.nan_to_num(b[:, i])).max())
        best = _worse(best, dict(g, axis=i, gap=g["gap"] * mine / top if math.isfinite(g["gap"]) else math.inf))
    if A.frames is None or B.frames is None or np.shape(A.frames) != np.shape(B.frames):
        return best
    for p, q in ((A.frames, B.frames), (B.frames, A.frames)):
        i = int(np.argmax([np.sqrt((np.asarray(f, float) ** 2).sum(axis=1).max()) for f in p]))
        late = 1 + int(LATE * i)
        near = [_vector(p[i], q[j], sets) for j in range(max(i - late, 0), min(i + late + 1, len(q)))]
        best = _worse(best, min(near, key=lambda g: g["gap"]))
    return best


def _harmonic(A, B, sets):
    """Two harmonic results: the probe over the whole sweep; at the peak how far every point swings, and the shape at the
    worst moment (either sign)."""
    from .harmonic import amplitude
    a, b = (np.asarray(r.harm.get("h_field")) for r in (A, B))
    if a.shape != b.shape or a.ndim != 2:
        return None
    u, w = (np.repeat(amplitude(x)[:, None], 3, axis=1) for x in (a, b))
    g = dict(_vector(u, w, sets), axis=None)
    if all(r.harm.get(k) is not None for r in (A, B) for k in ("h_f", "h_u")):
        g = _worse(g, _curves(*(x for r in (A, B) for x in (np.asarray(r.harm["h_f"], float),
                                                           amplitude(np.asarray(r.harm["h_u"]).reshape(-1, 3))))))
    if A.disp is None or B.disp is None:
        return g
    return _worse(g, min(_vector(A.disp, B.disp, sets), _vector(A.disp, -np.asarray(B.disp), sets),
                         key=lambda q: q["gap"]))


def _stress(A, B, whole):
    """Largest stress, body by body, at the place where each of the two solvers has it (r.check of both)."""
    best = {"gap": 0.0}
    for p, q in zip(A["peaks"], B["peaks"]):
        if not (math.isfinite(p["value"]) and math.isfinite(q["value"])):
            return {"gap": math.inf, "why": NAN}
        size = max(p["value"], q["value"], FLOOR * whole) or 1.0
        for mine, other, v in ((p, q, B["vm"]), (q, p, A["vm"])):
            there = float(np.nanmax(np.r_[v[mine["ring"]], 0.0]))
            if (A["own"] or B["own"]) and there >= PLACE * mine["value"]:
                gap = abs(mine["value"] - other["value"]) / size
            else:                                    # one function reads it for all, or it is not there at all
                gap = abs(mine["value"] - there) / size
            apart = _excuse(mine, A["u"], B["u"]) * mine["value"] / size if gap > STRESS and A["u"] is not None \
                and B["u"] is not None else 0.0
            best = _worse(best, {"gap": gap, "node": mine["node"], "body": mine["name"], "apart": apart,
                                 "at": mine["at"], "seen": (mine["value"], there), "meet": len(mine["conn"]),
                                 "moved": None if A["u"] is None or B["u"] is None else float(np.abs(
                                     np.asarray(A["u"], float)[mine["ring"]] - np.asarray(B["u"], float)[mine["ring"]]).max()),
                                 "soft": STRESS < gap <= apart})
    return best


def _shapes(A, B, x, y, tol):
    """What is left of A's mode shapes after the best fit by B's modes of the same frequency (load factor): (worst, modes
    that are not judged because others of their group may not have been computed)."""
    best, cut = None, []
    for i, (f, a) in enumerate(zip(x, A)):
        a = np.asarray(a, float).reshape(-1)
        wide = max(tol * abs(f), 10.0 * abs(f - y[i]) if i < len(y) else 0.0)
        M = [np.asarray(b, float).reshape(-1) for b, w in zip(B, y) if abs(w - f) <= wide]
        if not _finite(a) or not all(len(m) == len(a) and _finite(m) for m in M):
            return {"gap": math.inf, "mode": i, "why": NAN}, cut
        top, left = float(np.linalg.norm(a.reshape(-1, 3), axis=1).max()), a
        if M and top > 0:
            M = np.stack([m / (np.abs(m).max() or 1.0) for m in M], axis=1)
            left = a - M @ np.linalg.lstsq(M.T @ M, M.T @ a, rcond=None)[0]
        e = np.linalg.norm(left.reshape(-1, 3), axis=1)
        gap = float(e.max() / top) if top > 0 else math.inf
        if SHAPE < gap < math.inf and max(abs(w) for w in y) - abs(f) <= wide:
            cut.append(i)
            continue
        best = _worse(best, {"gap": gap, "mode": i, "node": int(np.argmax(e))})
    return best, cut


# ------------------------------------------------------------------ solvers that are no second opinion
def _own_numbers(r):
    """The arrays a solver computes itself: two solvers never get the same ones to the last digit."""
    for d, keys in (("fw", ("S", "eig_f")), ("mag", ("probe_B",)), ("vibro", ("va_pp", "va_mf")), ("cdamage", ("curve",)),
                    ("mfg", ("probe_T", "t_solid")), ("harm", ("h_field",)), ("shock", ("rs_gam",))):
        v = getattr(r, d, None) or {}
        for k in keys:
            if v.get(k) is not None:
                yield f"{d}.{k}", np.asarray(v[k])
    for k in ("disp", "frames", "hist_u", "temp", "volt", "freqs", "factors", "pprobe", "charges"):
        v = getattr(r, k, None)
        if v is not None and len(v):
            yield k, np.asarray(v)
    for i, m in enumerate(getattr(r, "modes", None) or []):
        yield f"mode {i}", np.asarray(m)


def _same(a, b):
    """Two arrays equal to the last digit, with at least three values for which that is no accident: a uniform temperature
    is given, a result file prints 7 digits, and single-precision fields of two good solvers may round alike."""
    if a.shape != b.shape or a.dtype not in (np.float64, np.complex128) or not np.array_equal(a, b):
        return False
    v = np.unique(np.abs(a[np.isfinite(a)]))
    v = v[v > 0]
    return sum(float(f"{x:.8g}") != float(x) for x in v[::max(len(v) // 50, 1)]) >= 3


def without_copies(results):
    """(results that count, {solver: the one whose numbers it returned})."""
    keep, copies = [], {}
    for r in results:
        mine = dict(_own_numbers(r))
        twin = next((q for q in keep if any(k in mine and _same(mine[k], v) for k, v in _own_numbers(q))), None)
        if twin is None:
            keep.append(r)
        else:
            copies[r.solver] = twin.solver
    return keep, copies


# ------------------------------------------------------------------ everything together
class Look:
    """What the comparison of the fields found.
    gaps {row: the worst difference with its place}, near {row: {solver: distance to the closest other one}}, cut (modes
    not judged), copies {solver: whose numbers it returned}, dead (nothing happened under a load), meshes (False: every
    solver has a mesh of its own, no field was compared), span; after solvers.verdict also spreads and limits {row: value},
    bad and soft [rows], lost [rows without a number]."""

    def __init__(self):
        self.gaps, self.near, self.cut, self.copies, self.dead, self.meshes, self.span = {}, {}, [], {}, False, True, 1.0
        self.spreads, self.limits, self.bad, self.soft, self.lost = {}, {}, [], [], []
        self.hot = 0.0

    def add(self, row, a, b, g):
        if g is None:
            return
        self.gaps[row] = _worse(self.gaps.get(row), dict(g, pair=(a, b)))
        d = self.near.setdefault(row, {})
        for s in (a, b):
            d[s] = min(d.get(s, math.inf), g["gap"])


STRESS_ROW = {"dynamic": VM_DYN, "creep": "max von Mises stress at the end (MPa)",
              "harmonic": "max von Mises stress at the peak, worst phase (MPa)",
              "shock": "max von Mises stress of the combined components (MPa)",
              "shell": "max von Mises stress on the faces (MPa)"}
MOVE_ROW = {"creep": "max displacement at the end (mm)", "shock": "max displacement, combined (mm)"}


def _one_mesh(a, b):
    a, b = getattr(a, "nodes", None), getattr(b, "nodes", None)
    return a is None or b is None or a is b or np.shape(a) == np.shape(b) and np.allclose(a, b, rtol=0, atol=1e-6)


def _pair(study, A, B, o, whole, tol):
    """Everything two results have in common, onto the look `o`."""
    kind, a, b = study.type, A.solver, B.solver
    ca, cb = getattr(A, "check", None) or {}, getattr(B, "check", None) or {}

    def both(k):
        return getattr(A, k, None) is not None and getattr(B, k, None) is not None
    every = np.arange(len(A.nodes)) if getattr(A, "nodes", None) is not None else np.zeros(0, int)
    s = ca.get("sets") or [("", every, every)]
    if both("disp") and kind in MOVES + ("shell",):
        u, w, t = A.disp, B.disp, s
        if "u" in (getattr(A, "shell", None) or {}) and "u" in (getattr(B, "shell", None) or {}):
            u, w = A.shell["u"], B.shell["u"]        # beams: at their own nodes (CalculiX gives no turn of the section)
            t = [("", np.arange(len(u)), np.arange(len(u)))]
        o.add(MOVE_ROW.get(kind, "max displacement (mm)"), a, b, _vector(u, w, t))
    if both("temp") and kind in ("thermal", "thermal_stress"):
        o.add("max temperature (°C)", a, b, _level(A.temp, B.temp, s, o.span))
    if both("temp") and kind == "electric":
        o.add("max potential (V)", a, b, _level(A.temp, B.temp, s, o.span))
    for k, there in (("temp", kind == "piezo"), ("volt", kind == "thermal_stress")):
        if there and both(k):
            u, w = np.asarray(getattr(A, k), float), np.asarray(getattr(B, k), float)
            row = VOLT_I if k == "volt" and any(l.kind == "current" for l in study.loads) else VOLT
            o.add(row, a, b, _level(u, w, s, max(np.ptp(np.nan_to_num(u)), np.ptp(np.nan_to_num(w)), 1e-300)))
    if kind in ("thermal", "thermal_stress") and both("frames") and both("times") and len(A.frames) > 2:
        # (without t = 0, which is given and not computed: a face that is set to 100 degC at that moment has its start
        # temperature in one solver's first frame and 100 degC in the next one's)
        i = 1 if A.times[0] <= 0 and len(A.frames) == len(B.frames) else 0
        o.add(f"max temperature at t = {A.times[len(A.frames) // 2]:g} s (°C)", a, b,
              _level(A.frames[i:], B.frames[i:], s, o.span))
    if kind == "dynamic" and both("hist_u"):
        o.add("peak displacement at the probe (mm)", a, b, _over_time(A, B, s))
    if kind == "harmonic" and both("harm"):
        o.add("peak displacement amplitude at the probe (mm)", a, b, _harmonic(A, B, s))
    if kind == "acoustic_harm" and both("modes") and both("freqs"):
        for f, p, q in zip(A.freqs, A.modes, B.modes):
            if np.shape(p) == np.shape(q) and np.ndim(p) == 2:
                p, q = np.asarray(p, float)[:, 2], np.asarray(q, float)[:, 2]
                o.add(f"|p| at probe, {f:g} Hz (Pa)", a, b,
                      _level(p, q, s, max(np.abs(np.nan_to_num(np.r_[p, q])).max(), 1e-300)))
    if both("reaction"):
        x, y = np.asarray(A.reaction, float), np.asarray(B.reaction, float)
        size = max(np.linalg.norm(x), np.linalg.norm(y))
        g = float(np.linalg.norm(x - y) / size) if size > 0 else 0.0
        o.add("base reaction, combined (N)" if kind == "shock" else "reaction force (N)", a, b,
              {"gap": g if math.isfinite(g) else math.inf, "force": True})
    if ca.get("peaks") and cb.get("peaks"):
        row = STRESS_ROW.get(kind, VM)
        if kind == "fatigue":
            from .fatigue import output_names
            row = output_names(study)[0]
        g = _stress(ca, cb, whole)
        if row in ROW_TOL or g["gap"] > STRESS and not g.get("soft"):
            o.add(row, a, b, g)                      # (a row with a limit of its own: only a peak in another place)
    if kind in MODES and both("modes"):
        x, y = (getattr(r, "freqs", None) or getattr(r, "factors", None) or [] for r in (A, B))
        for p, q, u, w in ((A, B, x, y), (B, A, y, x)):
            if len(u) and len(w):
                g, cut = _shapes(p.modes, q.modes, u, w, tol)
                o.add(SHAPES, a, b, g)
                o.cut = sorted(set(o.cut) | set(cut))


def look(study, results, tol) -> Look:
    """Compares the fields of every pair of solvers. `tol`: the study's tolerance (for modes that belong together)."""
    o, kind = Look(), study.type
    counted, o.copies = without_copies(results)
    if kind in ("thermal", "thermal_stress", "electric"):
        o.span = span(study, results)
    checks = [getattr(r, "check", None) or {} for r in counted]
    o.hot = hot_stress(study, counted)
    whole = max([p["value"] for c in checks for p in c.get("peaks", []) if math.isfinite(p["value"])] +
                [o.hot])
    if kind in FIELDS:
        for i, A in enumerate(counted):
            for B in counted[i + 1:]:
                if _one_mesh(A, B):
                    _pair(study, A, B, o, whole, tol)
                else:
                    o.meshes = False
    for r, c in zip(counted, checks):
        F, R = c.get("load"), getattr(r, "reaction", None)
        if F is not None and R is not None and np.linalg.norm(F) > 0:
            g = float(np.linalg.norm(np.asarray(R, float) + F) / np.linalg.norm(F))
            o.gaps[CARRIED] = _worse(o.gaps.get(CARRIED), {"gap": g if math.isfinite(g) else math.inf, "pair": (r.solver,)})
    if kind in MOVES + ("dynamic",) and counted:
        moved = [getattr(r, "frames" if kind == "dynamic" else "disp", None) for r in counted]
        o.dead = all(u is not None and np.size(u) > 0 and not np.any(u) for u in moved)
    return o


MUST = ("max displacement", "peak displacement", "RMS displacement", "max temperature", "min temperature", "mode ",
        "buckling factor", "|p| at", "|u| at", "max potential", "min potential", "reaction force", "max von Mises",
        "smallest factor", "coupled mode")


def must_exist(row) -> bool:
    """A number that a finished run always has: when no solver gives one, that is a failure and not 'does not exist for
    this run'."""
    return row.startswith(MUST)
