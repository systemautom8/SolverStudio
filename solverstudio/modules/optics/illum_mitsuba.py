"""Second, independent solver: Mitsuba 3 (EPFL Realistic Graphics Lab) light tracer.

Mitsuba's particle tracer ('ptracer') follows light from the sources with its own BVH, its own emitters (area /
directional area / point), its own BSDFs (dielectric with exact Fresnel, conductor, diffuse) and its own Russian
roulette, and connects every non-specular surface point it reaches to the sensor. The sensor is a thin
orthographic meter written here: a film lying 'eps' in front of the target, onto which only points of the target
itself (its raster, within eps of its plane) are projected. The target is made a Lambertian surface of known
reflectance rho, so the radiance the film records is L = rho E / pi and the illuminance is E = pi L / rho. A black
target is given rho = 0.001 for this measurement (it then returns 0.1 % of the light it receives - negligible).
Every absorbing surface is a zero-reflectance specular conductor, so the tracer does not stop there to connect.

The sensor is Python, so one Mitsuba thread is fastest (more threads only queue for the interpreter); the batches
are spread over several worker processes instead (python -m solverstudio.modules.optics.illum_mitsuba), each batch
with its own seed - the answer does not depend on how many processes ran it.

Units: millimetres, lumens. Coordinates are shifted to the model's centre (Mitsuba works in single precision)."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import threading
import time

import numpy as np

from . import illum_trace as tr

RHO_BLACK = 1e-3
_LOCK = threading.Lock()
_STATE = {"variant": None, "meters": {}, "next": 1}
GPU_VARIANT = "cuda_ad_rgb"
_GPU = {"checked": False, "ok": False, "why": ""}


def available():
    """Installed? Checked WITHOUT importing it: Mitsuba (Dr.Jit) is only ever loaded in the worker processes - once
    loaded into the GUI process its native thread pool turns process exit into a fail-fast crash (found
    2026-12-10 by tests/gui_smoke_new_study.py, exit 0xC0000409)."""
    import importlib.util
    try:
        return importlib.util.find_spec("mitsuba") is not None and importlib.util.find_spec("drjit") is not None
    except Exception:  # noqa: BLE001
        return False


def version():
    try:
        from importlib.metadata import version as _v
        return _v("mitsuba")
    except Exception:  # noqa: BLE001
        return ""


def _mi(variant="scalar_rgb"):
    import mitsuba as mi
    if _STATE["variant"] == variant:
        return mi
    if _STATE["variant"] is not None:
        raise RuntimeError("one Mitsuba variant per worker process")
    mi.set_variant(variant)
    mi.set_log_level(mi.LogLevel.Error)
    try:
        mi.Thread.thread().logger().clear_appenders()     # no progress bar on the console; errors still raise
    except Exception:  # noqa: BLE001
        pass
    if variant.startswith("scalar"):
        _register_scalar_meter(mi)
    else:
        _register_jit_meter(mi)
    _STATE["variant"] = variant
    return mi


def _register_jit_meter(mi):
    """The same orthographic meter for the GPU (JIT) variants: written with Dr.Jit array operations only (no
    Python branching), so Mitsuba traces it into its GPU kernel; the target raster is a GPU array."""
    import drjit as dr

    class OrthoMeterJIT(mi.Sensor):
        def __init__(self, props):
            mi.Sensor.__init__(self, props)
            m = _STATE["meters"][int(props["key"])]
            o, n = np.asarray(m["o"], float), np.asarray(m["n"], float)
            Lu, Lv = float(m["Lu"]), float(m["Lv"])
            mask = m["mask"]
            self.mh, self.mw = (int(x) for x in mask.shape)
            self.o = mi.ScalarPoint3f(*(float(x) for x in o))
            self.n = mi.ScalarVector3f(*(float(x) for x in n))
            self.eu = mi.ScalarVector3f(*(float(x) * self.mw / Lu for x in m["eu"]))
            self.ev = mi.ScalarVector3f(*(float(x) * self.mh / Lv for x in m["ev"]))
            self.eps = float(m["eps"])
            self.su, self.sv = int(m["nu"]) / self.mw, int(m["nv"]) / self.mh
            self.w = 1.0 / (Lu * Lv)
            self.mask = mi.Float(np.ascontiguousarray(mask, dtype=np.float32).ravel())

        def sample_direction(self, it, sample, active=True):
            d = it.p - mi.Point3f(self.o)
            h = dr.dot(d, mi.Vector3f(self.n))
            u = dr.dot(d, mi.Vector3f(self.eu))
            v = dr.dot(d, mi.Vector3f(self.ev))
            ok = active & (dr.abs(h) < self.eps) & (u >= 0) & (u < self.mw) & (v >= 0) & (v < self.mh)
            iu = mi.UInt32(dr.clip(u, 0, self.mw - 1))
            iv = mi.UInt32(dr.clip(v, 0, self.mh - 1))
            ok &= dr.gather(mi.Float, self.mask, iv * self.mw + iu, ok) > 0.5
            k = self.eps - h
            ds = dr.zeros(mi.DirectionSample3f, dr.width(h))
            ds.p = it.p + mi.Vector3f(self.n) * k
            ds.d = mi.Vector3f(self.n)
            ds.dist = k
            ds.n = mi.Normal3f(-mi.Vector3f(self.n))
            ds.uv = mi.Point2f(u * self.su, v * self.sv)
            ds.pdf = dr.select(ok, 1.0, 0.0)
            ds.delta = mi.Bool(True)
            return ds, mi.Color3f(dr.select(ok, self.w, 0.0))

        def pdf_direction(self, it, ds, active=True):
            return mi.Float(0.0)

        def eval(self, si, active=True):
            return mi.Color3f(0.0)

        def sample_ray(self, time_, sample1, sample2, sample3, active=True):
            return mi.Ray3f(mi.Point3f(0.0), mi.Vector3f(0.0, 0.0, 1.0), time_), mi.Color3f(0.0)

        def bbox(self):
            return mi.ScalarBoundingBox3f()

        def to_string(self):
            return "SolverStudioOrthoMeterJIT"

    mi.register_sensor("ss_orthometer", lambda props: OrthoMeterJIT(props))


def _register_scalar_meter(mi):
    class OrthoMeter(mi.Sensor):
        def __init__(self, props):
            mi.Sensor.__init__(self, props)
            m = _STATE["meters"][int(props["key"])]
            ox, oy, oz = (float(x) for x in m["o"])
            nx, ny, nz = (float(x) for x in m["n"])
            Lu, Lv = float(m["Lu"]), float(m["Lv"])
            eps = float(m["eps"])
            mask = m["mask"]
            mh, mw = mask.shape
            # plain-number projection: (u, v, h) = A . (p - o); u, v in mask pixels, h in mm above the plane
            A = np.array([np.asarray(m["eu"], float) * mw / Lu, np.asarray(m["ev"], float) * mh / Lv,
                          np.asarray(m["n"], float)])
            a = [[float(x) for x in row] for row in A]
            mrows = [bytes(r) for r in mask.astype(np.uint8)]
            su, sv = int(m["nu"]) / mw, int(m["nv"]) / mh
            dvec = mi.Vector3f(nx, ny, nz)
            nvec = mi.Normal3f(-nx, -ny, -nz)
            wcol = mi.Color3f(1.0 / (Lu * Lv))
            zero = mi.Color3f(0.0)
            Point3f, Point2f, DS = mi.Point3f, mi.Point2f, mi.DirectionSample3f

            def sample_direction(it, sample, active=True):
                x, y, z = it.p
                x, y, z = x - ox, y - oy, z - oz
                h = a[2][0] * x + a[2][1] * y + a[2][2] * z         # height above the target plane
                ds = DS()
                if -eps < h < eps:
                    u = a[0][0] * x + a[0][1] * y + a[0][2] * z
                    v = a[1][0] * x + a[1][1] * y + a[1][2] * z
                    if 0.0 <= u < mw and 0.0 <= v < mh and mrows[int(v)][int(u)]:
                        k = eps - h                                 # film point straight above, eps over the plane
                        ds.p = Point3f(x + ox + k * nx, y + oy + k * ny, z + oz + k * nz)
                        ds.d = dvec
                        ds.dist = k
                        ds.n = nvec
                        ds.uv = Point2f(u * su, v * sv)
                        ds.pdf = 1.0
                        ds.delta = True
                        return ds, wcol
                ds.pdf = 0.0
                return ds, zero
            self._sd = sample_direction

        def sample_direction(self, it, sample, active=True):
            return self._sd(it, sample, active)

        def pdf_direction(self, it, ds, active=True):
            return 0.0

        def eval(self, si, active=True):
            return mi.Color3f(0.0)

        def sample_ray(self, time_, sample1, sample2, sample3, active=True):
            return mi.Ray3f(mi.Point3f(0.0), mi.Vector3f(0.0, 0.0, 1.0), time_), mi.Color3f(0.0)

        def bbox(self):
            return mi.ScalarBoundingBox3f()

        def to_string(self):
            return "SolverStudioOrthoMeter"

    mi.register_sensor("ss_orthometer", lambda props: OrthoMeter(props))


def _write_ply(path, V, F):
    with open(path, "wb") as fh:
        fh.write(("ply\nformat binary_little_endian 1.0\n"
                  f"element vertex {len(V)}\nproperty float x\nproperty float y\nproperty float z\n"
                  f"element face {len(F)}\nproperty list uchar int vertex_indices\nend_header\n").encode("ascii"))
        fh.write(np.ascontiguousarray(V, dtype="<f4").tobytes())
        rec = np.empty(len(F), dtype=[("n", "u1"), ("i", "<i4", (3,))])
        rec["n"] = 3
        rec["i"] = F
        fh.write(rec.tobytes())


def _rgb(x):
    return {"type": "rgb", "value": [float(x)] * 3}


# ------------------------------------------------------------------ scene description (picklable / npz)
def spec_of(scene):
    """Everything Mitsuba needs, as plain arrays (centred coordinates)."""
    P = scene.nodes
    c0 = 0.5 * (P.min(axis=0) + P.max(axis=0))
    V = P - c0
    reach = float(np.abs(V).max()) + 1.0
    sp = dict(V=V, tris=scene.tris, kind=scene.kind, refl=scene.refl, nglass=scene.nglass, tgt=scene.tgt,
              src=scene.src, eps=np.array(5e-4 * reach),       # > Mitsuba's ray offset (~1e-4 |p|, single precision)
              s_kind=np.array([s.kind for s in scene.sources], np.int64),
              s_lumens=np.array([s.lumens for s in scene.sources], float),
              s_area=np.array([s.area for s in scene.sources], float),
              s_pos=np.array([(s.pos - c0) if s.pos is not None else (0.0, 0.0, 0.0) for s in scene.sources],
                             float).reshape(-1, 3))
    for k, tg in enumerate(scene.targets):
        sp[f"t{k}_o"] = tg.o - c0
        sp[f"t{k}_eu"], sp[f"t{k}_ev"], sp[f"t{k}_n"] = tg.eu, tg.ev, tg.n
        sp[f"t{k}_grid"] = np.array([tg.nu, tg.nv, tg.du, tg.dv, tg.reflectance], float)
        sp[f"t{k}_mask"] = tg.mask
    sp["ntgt"] = np.array(len(scene.targets))
    return sp


def _load(mi, sp, tmp):
    """Mitsuba scene from a spec: one shape per (kind, reflectance, index, target, source), one meter per target."""
    # Russian roulette from the 5th bounce (Mitsuba's default; unbiased) - a matte room would otherwise call the
    # Python sensor ~30 times per path before the roulette starts
    sd = {"type": "scene",
          "integrator": {"type": "ptracer", "max_depth": tr.MAX_DEPTH, "rr_depth": 5, "hide_emitters": True}}
    kind, refl, ng, tgt, src = sp["kind"], sp["refl"], sp["nglass"], sp["tgt"], sp["src"]
    key = np.stack([kind, np.round(refl, 12) * 1e12, np.round(ng, 12) * 1e12, tgt, src], axis=1)
    uk, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.ravel()
    for g in range(len(uk)):
        sel = np.nonzero(inv == g)[0]
        T = sp["tris"][sel]
        used, Tl = np.unique(T, return_inverse=True)
        path = os.path.join(tmp, f"g{g}.ply")
        _write_ply(path, sp["V"][used], Tl.reshape(-1, 3))
        kd, rf, n_, tg, sr = int(kind[sel[0]]), float(refl[sel[0]]), float(ng[sel[0]]), int(tgt[sel[0]]), int(src[sel[0]])
        if tg >= 0:
            bsdf = {"type": "diffuse", "reflectance": _rgb(rf if kd == tr.DIFFUSE else RHO_BLACK)}
        elif kd == tr.MIRROR:
            bsdf = {"type": "twosided", "bsdf": {"type": "conductor", "material": "none",
                                                 "specular_reflectance": _rgb(rf)}}
        elif kd == tr.DIFFUSE:
            bsdf = {"type": "twosided", "bsdf": {"type": "diffuse", "reflectance": _rgb(rf)}}
        elif kd == tr.GLASS:
            bsdf = {"type": "dielectric", "int_ior": n_, "ext_ior": 1.0}
        else:
            bsdf = {"type": "conductor", "material": "none", "specular_reflectance": _rgb(0.0)}    # absorber
        shape = {"type": "ply", "filename": path, "face_normals": True, "bsdf": bsdf}
        if sr >= 0:
            lm, ar = float(sp["s_lumens"][sr]), float(sp["s_area"][sr])
            if int(sp["s_kind"][sr]) == tr.SRC_BEAM:
                shape["emitter"] = {"type": "directionalarea", "radiance": _rgb(lm / ar)}
            else:
                shape["emitter"] = {"type": "area", "radiance": _rgb(lm / (np.pi * ar))}
        sd[f"shape{g}"] = shape
    for k in range(len(sp["s_kind"])):
        if int(sp["s_kind"][k]) == tr.SRC_POINT:
            sd[f"point{k}"] = {"type": "point", "position": [float(x) for x in sp["s_pos"][k]],
                               "intensity": _rgb(float(sp["s_lumens"][k]) / (4.0 * np.pi))}
    keys = []
    for k in range(int(sp["ntgt"])):
        nu, nv, du, dv, _r = sp[f"t{k}_grid"]
        mk = _STATE["next"]
        _STATE["next"] += 1
        _STATE["meters"][mk] = dict(o=sp[f"t{k}_o"], eu=sp[f"t{k}_eu"], ev=sp[f"t{k}_ev"], n=sp[f"t{k}_n"],
                                    Lu=nu * du, Lv=nv * dv, eps=float(sp["eps"]), mask=sp[f"t{k}_mask"],
                                    nu=int(nu), nv=int(nv))
        keys.append(mk)
        sd[f"meter{k}"] = {"type": "ss_orthometer", "key": mk,
                           "film": {"type": "hdrfilm", "width": int(nu), "height": int(nv),
                                    "rfilter": {"type": "box"}, "pixel_format": "rgb", "component_format": "float32"},
                           "sampler": {"type": "independent", "sample_count": 1}}
    try:
        return mi.load_dict(sd)
    finally:
        for mk in keys:
            _STATE["meters"].pop(mk, None)


def render_tasks(sp, tasks, workdir=None, variant="scalar_rgb"):
    """tasks: [(target k, batch b, spp, seed)] -> {(k, b): lm per cell (nv, nu)}. CPU (scalar_rgb): one Mitsuba
    thread. GPU (cuda_ad_rgb): the meter is compiled into the card's kernel, every light path of a batch at once."""
    with _LOCK:
        mi = _mi(variant)
        import drjit as dr
        threads = dr.thread_count()
        if variant.startswith("scalar"):
            dr.set_thread_count(1)    # the sensor is Python: more threads only fight over the GIL (4x slower)
        tmp = tempfile.mkdtemp(prefix="ss_mitsuba_", dir=workdir if workdir and os.path.isdir(workdir) else None)
        out = {}
        try:
            msc = _load(mi, sp, tmp)
            for k, b, spp, seed in tasks:
                nu, nv, du, dv, rho = sp[f"t{k}_grid"]
                rho = rho if rho > 0 else RHO_BLACK
                img = np.array(mi.render(msc, sensor=int(k), spp=int(spp), seed=int(seed)))
                out[(int(k), int(b))] = np.pi * img[:, :, 0].astype(float) * (du * dv) / rho    # lm per cell
        finally:
            dr.set_thread_count(threads)
            for f in os.listdir(tmp):
                try:
                    os.remove(os.path.join(tmp, f))
                except OSError:
                    pass
            try:
                os.rmdir(tmp)
            except OSError:
                pass
        return out


class MitsubaResult:
    def __init__(self):
        self.solver = f"Mitsuba {version()} light tracer"
        self.maps, self.maps_se, self.target_flux, self.target_se = [], [], [], []
        self.seconds = 0.0
        self.nphot = 0
        self.processes = 1
        self.device = "CPU"


def default_processes(ntasks):
    return max(1, min(8, (os.cpu_count() or 2) // 2, ntasks))


def _flags():
    return subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0


def _root():
    return os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))


def gpu_available(refresh=False):
    """Can Mitsuba run on this PC's graphics card (variant cuda_ad_rgb: an NVIDIA card and its driver; no CUDA
    toolkit needed)? Checked once per session, in a child process that runs a real kernel on the card - Mitsuba is
    never loaded into the calling process. SOLVERSTUDIO_NO_GPU=1 switches the card off (CPU workers only)."""
    if _GPU["checked"] and not refresh:
        return _GPU["ok"]
    _GPU["checked"] = True
    if os.environ.get("SOLVERSTUDIO_NO_GPU", "").strip() not in ("", "0"):
        _GPU.update(ok=False, why="switched off (SOLVERSTUDIO_NO_GPU)")
        return False
    if not available():
        _GPU.update(ok=False, why="Mitsuba is not installed")
        return False
    try:
        p = subprocess.run([sys.executable, "-m", "solverstudio.modules.optics.illum_mitsuba", "--gpu-check"],
                           cwd=_root(), capture_output=True, timeout=300, creationflags=_flags())
        out = (p.stdout or b"").decode("utf-8", "replace").strip().splitlines()
        ok = p.returncode == 0 and bool(out) and out[-1].startswith("GPU OK")
        why = out[-1][len("GPU OK"):].strip(" :") if ok else \
            ((p.stderr or b"").decode("utf-8", "replace").strip().splitlines() or ["no NVIDIA card"])[-1]
    except Exception as e:  # noqa: BLE001
        ok, why = False, str(e)
    _GPU.update(ok=ok, why=why)
    return ok


def gpu_name():
    """The card's name after gpu_available() (empty if none)."""
    return _GPU["why"] if _GPU["ok"] else ""


def run(scene, nphot=1_000_000, seed=1, batches=16, workdir=None, log=None, processes=None, device="auto"):
    """Illuminance maps of every target of an illum_scene.Scene with Mitsuba's light tracer, in worker processes
    (never in the calling process - see available()). device: 'auto' = the graphics card when there is a usable
    one, otherwise CPU worker processes; 'gpu' / 'cpu' force one (the expected answer is the same - only the
    random numbers differ)."""
    t0 = time.time()
    sp = spec_of(scene)
    tasks = []
    res = MitsubaResult()
    for k, tg in enumerate(scene.targets):
        npix = tg.nu * tg.nv
        spp = max(1, int(np.ceil(nphot / batches / npix)))
        for b in range(batches):
            tasks.append((k, b, spp, int(seed) * 7919 + 104729 * k + b))
        res.nphot += spp * npix * batches
    gpu = device == "gpu" or (device == "auto" and gpu_available())
    if gpu:
        gpu_available()                       # (cached) - for the card's name in the log
        nproc = 1
        imgs = _run_children(sp, tasks, 1, workdir, variant=GPU_VARIANT)
        res.device = f"GPU ({gpu_name() or 'NVIDIA'})"
    else:
        nproc = max(1, processes or default_processes(len(tasks)))
        imgs = _run_children(sp, tasks, nproc, workdir)
    for k, tg in enumerate(scene.targets):
        R = np.array([imgs[(k, b)] for b in range(batches)])
        res.maps.append(R.mean(axis=0))
        res.maps_se.append(R.std(axis=0, ddof=1) / np.sqrt(batches) if batches > 1 else np.zeros(R.shape[1:]))
        tot = R.sum(axis=(1, 2))
        res.target_flux.append(float(tot.mean()))
        res.target_se.append(float(tot.std(ddof=1) / np.sqrt(batches)) if batches > 1 else 0.0)
    res.processes = nproc
    res.seconds = time.time() - t0
    if log:
        where = f"on the {res.device}" if gpu else f"{nproc} CPU process{'es' if nproc > 1 else ''}"
        log(f"  Mitsuba {version()} light tracer: {res.nphot:,} light paths in {res.seconds:.1f} s ({where})")
    return res


def _run_children(sp, tasks, nproc, workdir, variant="scalar_rgb"):
    tmp = tempfile.mkdtemp(prefix="ss_mitsuba_jobs_", dir=workdir if workdir and os.path.isdir(workdir) else None)
    try:
        spec = os.path.join(tmp, "spec.npz")
        np.savez(spec, **sp)
        chunks = [tasks[i::nproc] for i in range(nproc)]
        procs = []
        for i, ch in enumerate(chunks):
            tj, out = os.path.join(tmp, f"tasks{i}.json"), os.path.join(tmp, f"out{i}.npz")
            with open(tj, "w", encoding="utf-8") as fh:
                json.dump([list(map(int, t)) for t in ch], fh)
            procs.append((subprocess.Popen([sys.executable, "-m", "solverstudio.modules.optics.illum_mitsuba", spec,
                                            tj, out, variant], cwd=_root(), stdout=subprocess.PIPE,
                                           stderr=subprocess.PIPE, creationflags=_flags()), out))
        imgs = {}
        errs = []
        for p, out in procs:
            _o, e = p.communicate()
            if p.returncode != 0 or not os.path.exists(out):
                errs.append((e or b"").decode("utf-8", "replace").strip().splitlines()[-3:])
                continue
            with np.load(out) as z:
                for name in z.files:
                    _, k, b = name.split("_")
                    imgs[(int(k), int(b))] = z[name]
        if errs:
            raise RuntimeError("Mitsuba worker failed: " + " | ".join(" / ".join(x) for x in errs))
        return imgs
    finally:
        for f in os.listdir(tmp):
            try:
                os.remove(os.path.join(tmp, f))
            except OSError:
                pass
        try:
            os.rmdir(tmp)
        except OSError:
            pass


def _child(spec_path, tasks_path, out_path, variant="scalar_rgb"):
    with np.load(spec_path) as z:
        sp = {k: z[k] for k in z.files}
    with open(tasks_path, encoding="utf-8") as fh:
        tasks = [tuple(t) for t in json.load(fh)]
    imgs = render_tasks(sp, tasks, os.path.dirname(spec_path), variant)
    np.savez(out_path, **{f"img_{k}_{b}": v for (k, b), v in imgs.items()})


def _gpu_check():
    """Child: set the GPU variant and run a real kernel on the card; prints 'GPU OK: <card name>'."""
    import mitsuba as mi
    mi.set_variant(GPU_VARIANT)
    import drjit as dr
    x = dr.arange(mi.Float, 1024)
    s = float(np.array(dr.sum(x * 2.0)).ravel()[0])
    if abs(s - 1023 * 1024) > 1e-3 * 1023 * 1024:
        raise SystemExit(f"GPU kernel gave {s}")
    name = ""
    try:
        q = subprocess.run(["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"], capture_output=True,
                           timeout=30, creationflags=_flags())
        name = (q.stdout or b"").decode("utf-8", "replace").strip().splitlines()[0]
    except Exception:  # noqa: BLE001
        pass
    print(f"GPU OK: {name or 'NVIDIA'}", flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--gpu-check"]:
        _gpu_check()
    else:
        _child(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else "scalar_rgb")
