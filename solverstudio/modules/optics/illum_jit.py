"""Second illumination solver for what Mitsuba's own light tracer (ptracer) does not follow - polarisation (its
particle tracer carries light from the sources unpolarised: a slab at 45 deg read the unpolarised 90.015 lm against
the polarised 90.330, 2026-12-10), colour with dispersion (its dielectric has one refractive index),
lamps from photometric files (it has no such emitter) and curved targets (the app's meter is a plane). A light-transport loop written for this app that runs on Mitsuba 3 / Dr.Jit:
  * every intersection by Mitsuba's ray tracing (OptiX on an NVIDIA card, Embree / LLVM on the processor);
  * every lens surface by Mitsuba's own optics functions: mi.fresnel (reflectance, transmitted cosine, eta) and, with
    polarisation, mi.mueller.specular_reflection / specular_transmission and mi.mueller.rotate_stokes_basis;
  * photons of equal flux from the sources, reflected or transmitted with the Fresnel probability of their own
    polarisation state, Russian roulette - the same bookkeeping as SolverStudio's tracer (illum_trace), by design.
So it is independent of illum_trace in its geometry (BVH and intersection) and in its optics formulas, not in the
Monte Carlo scheme. It runs only in worker processes (python -m solverstudio.modules.optics.illum_mitsuba ... loop),
wavefront style: all photons of a batch advance one bounce per step.

Units: millimetres, lumens. Coordinates shifted to the model's centre (single precision), as in illum_mitsuba.
"""
from __future__ import annotations

import math
import os

import numpy as np

ABSORB, MIRROR, DIFFUSE, GLASS = 0, 1, 2, 3          # illum_trace's surface kinds
SRC_LAMBERT, SRC_BEAM, SRC_POINT, SRC_IES = 0, 1, 2, 3
MAX_DEPTH = 1000
RR_DEPTH = 32


def _ply(path, V, F):
    with open(path, "wb") as fh:
        fh.write(("ply\nformat binary_little_endian 1.0\n"
                  f"element vertex {len(V)}\nproperty float x\nproperty float y\nproperty float z\n"
                  f"element face {len(F)}\nproperty list uchar int vertex_indices\nend_header\n").encode("ascii"))
        fh.write(np.ascontiguousarray(V, dtype="<f4").tobytes())
        rec = np.empty(len(F), dtype=[("n", "u1"), ("i", "<i4", (3,))])
        rec["n"] = 3
        rec["i"] = F
        fh.write(rec.tobytes())


def trace_batches(sp, tasks, tmp, variant):
    """tasks: [(batch b, photons n, seed)] -> {(target k, batch b): lm per cell (nv, nu)} for every target."""
    import mitsuba as mi
    mi.set_variant(variant)
    import drjit as dr
    pol = bool(mi.is_polarized)
    ray_eps = float(mi.math.RayEpsilon)

    def spawn(p, n, d):
        """Origin of a ray leaving the surface point p (normal n) along d, as Mitsuba's SurfaceInteraction::
        spawn_ray: (1 + max|p|) x RayEpsilon along the normal, to the side d goes. Along the normal it cannot cross a
        neighbouring facet (a step along a grazing ray can, at a concave edge); Mitsuba's own offset keeps the
        sideways shift of a tilted ray small (~1e-4 x the coordinates)."""
        mag = (1.0 + dr.maximum(dr.maximum(dr.abs(p.x), dr.abs(p.y)), dr.abs(p.z))) * ray_eps
        return p + n * dr.select(dr.dot(n, d) >= 0.0, mag, -mag)
    V = np.asarray(sp["V"], float)
    T = np.asarray(sp["tris"], np.int64)
    M = len(T)
    path = os.path.join(tmp, "all.ply")
    _ply(path, V, T)
    scene = mi.load_dict({"type": "scene", "all": {"type": "ply", "filename": path, "face_normals": True}})
    a, b_, c = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
    Nn = np.asarray(sp["normal"], float)
    f32 = lambda x: mi.Float(np.ascontiguousarray(x, dtype=np.float32).ravel())   # noqa: E731
    i32 = lambda x: mi.Int32(np.ascontiguousarray(x, dtype=np.int32).ravel())     # noqa: E731
    NRM, V0, E1, E2 = f32(Nn), f32(a), f32(b_ - a), f32(c - a)
    KIND, REFL, NG, TGT = i32(sp["kind"]), f32(sp["refl"]), f32(sp["nglass"]), i32(sp["tgt"])
    # targets
    K = int(sp["ntgt"])
    t_o, t_u, t_v, t_du, t_dv, t_nu, t_nv, t_off = [], [], [], [], [], [], [], []
    off = 0
    for k in range(K):
        nu, nv, du, dv, _r = sp[f"t{k}_grid"]
        t_o.append(sp[f"t{k}_o"]), t_u.append(sp[f"t{k}_eu"]), t_v.append(sp[f"t{k}_ev"])
        t_du.append(du), t_dv.append(dv), t_nu.append(int(nu)), t_nv.append(int(nv)), t_off.append(off)
        off += int(nu) * int(nv)
    nbins = max(off, 1)
    TO, TU, TV = f32(np.array(t_o).reshape(-1, 3)), f32(np.array(t_u).reshape(-1, 3)), f32(np.array(t_v).reshape(-1, 3))
    TDU, TDV, TNU, TNV, TOFF = f32(t_du), f32(t_dv), i32(t_nu), i32(t_nv), i32(t_off)
    TKIND = i32(sp["t_curved"]) if "t_curved" in sp else i32(np.zeros(max(K, 1)))
    TCELL = i32(sp["tcell"]) if "tcell" in sp else i32(np.full(M, -1))
    # emission table: one entry per point source and per emitting triangle, weight = its lumens
    s_kind = np.asarray(sp["s_kind"], np.int64)
    s_lm = np.asarray(sp["s_lumens"], float)
    s_area = np.asarray(sp["s_area"], float)
    s_pos = np.asarray(sp["s_pos"], float).reshape(-1, 3)
    src = np.asarray(sp["src"], np.int64)
    area = 0.5 * np.linalg.norm(np.cross(b_ - a, c - a), axis=1)
    e_type, e_ref, e_kind, e_w, e_src = [], [], [], [], []
    for s in range(len(s_kind)):
        if s_kind[s] in (SRC_POINT, SRC_IES):
            e_type.append(0), e_ref.append(s), e_kind.append(int(s_kind[s])), e_w.append(s_lm[s]), e_src.append(s)
    em = np.nonzero(src >= 0)[0]
    for j in em:
        s = src[j]
        e_type.append(1), e_ref.append(j), e_kind.append(int(s_kind[s])), e_w.append(area[j] * s_lm[s] / s_area[s])
        e_src.append(int(s))
    e_w = np.asarray(e_w, float)
    total = float(e_w.sum())
    dist = mi.DiscreteDistribution(mi.Float(e_w.astype(np.float32)))
    ETYPE, EREF, EKIND, ESRC = i32(e_type), i32(e_ref), i32(e_kind), i32(e_src)
    # colour: each source's bands in one row of NB (padded), the dispersive glass per triangle, Sellmeier table
    spectral = int(sp.get("spectral", 0)) == 1
    NB = int(sp.get("b_n", 1))
    BL, BC, BX, BZ = (f32(sp[key]) for key in ("b_lam", "b_cdf", "b_rx", "b_rz")) if spectral else (None,) * 4
    GID = i32(sp["gid"]) if spectral else None
    SMX, SMZ = (f32(sp["s_mx"]), f32(sp["s_mz"])) if spectral else (None, None)
    SELL = f32(sp["sell"]) if spectral else None
    # photometric-file lamps: two-level tables (theta row, then phi), the lamps' axes
    has_ies = int(sp.get("ies_n", 0)) > 0
    if has_ies:
        SIES, IMC, ICC = i32(sp["s_ies"]), f32(sp["ies_mcdf"]), f32(sp["ies_ccdf"])
        INT, INP = int(sp["ies_nt"]), int(sp["ies_np"])
        SFR = f32(sp["s_frame"])
    SPOS = f32(s_pos)
    eps = float(sp["eps"])

    def gv(arr, idx, active=True):
        return dr.gather(mi.Vector3f, arr, idx, active)

    def basis(n):
        sgn = dr.select(n.z >= 0, 1.0, -1.0)
        aa = -1.0 / (sgn + n.z)
        bb = n.x * n.y * aa
        return mi.Vector3f(1.0 + sgn * n.x * n.x * aa, sgn * bb, -sgn * n.x), mi.Vector3f(bb, sgn + n.y * n.y * aa, -n.y)

    out = {}
    for (b, n, seed) in tasks:
        n = int(n)
        w0 = total / n
        rng = mi.PCG32(size=n, initstate=int(seed) & 0xFFFFFFFF, initseq=dr.arange(mi.UInt64, n))
        idx = dist.sample(rng.next_float32())
        et = dr.gather(mi.Int32, ETYPE, idx)
        er = dr.gather(mi.Int32, EREF, idx)
        ek = dr.gather(mi.Int32, EKIND, idx)
        is_pt = et == 0
        # point sources: uniform over the sphere
        z = 1.0 - 2.0 * rng.next_float32()
        r = dr.safe_sqrt(1.0 - z * z)
        ph = 2.0 * math.pi * rng.next_float32()
        d_pt = mi.Vector3f(r * dr.cos(ph), r * dr.sin(ph), z)
        o_pt = gv(SPOS, er, is_pt)
        if has_ies:
            # a cell of the lamp's table: theta row by its marginal table, phi by the row's own; uniform in solid
            # angle inside the cell (cos theta and phi uniform between the cell's edges)
            is_ies = is_pt & (ek == SRC_IES)
            li = dr.gather(mi.Int32, SIES, er, is_ies)
            li = dr.maximum(li, 0)
            u1 = rng.next_float32()
            mrow = mi.UInt32(li * INT)
            it = dr.binary_search(0, INT - 1, lambda i_: dr.gather(mi.Float, IMC, mrow + i_, is_ies) < u1)
            u2 = rng.next_float32()
            crow = mi.UInt32((li * INT + mi.Int32(it)) * INP)
            ip = dr.binary_search(0, INP - 1, lambda i_: dr.gather(mi.Float, ICC, crow + i_, is_ies) < u2)
            th0 = mi.Float(it) * (math.pi / INT)
            ct0, ct1 = dr.cos(th0), dr.cos(th0 + math.pi / INT)
            ct = ct0 + (ct1 - ct0) * rng.next_float32()
            phi_i = (mi.Float(ip) + rng.next_float32()) * (2.0 * math.pi / INP)
            sn = dr.safe_sqrt(1.0 - ct * ct)
            f0 = mi.UInt32(er * 3)
            nad = dr.gather(mi.Vector3f, SFR, f0, is_ies)
            e0 = dr.gather(mi.Vector3f, SFR, f0 + 1, is_ies)
            e90 = dr.gather(mi.Vector3f, SFR, f0 + 2, is_ies)
            d_ies = ct * nad + sn * (dr.cos(phi_i) * e0 + dr.sin(phi_i) * e90)
            d_pt = dr.select(is_ies, d_ies, d_pt)
        # triangle sources: uniform point; beam along the normal, Lambert cosine-weighted
        jt = dr.select(is_pt, 0, er)
        sa = dr.sqrt(rng.next_float32())
        sb = rng.next_float32()
        uu, vv = sa * (1.0 - sb), sa * sb
        nt = gv(NRM, jt)
        o_tr = gv(V0, jt) + uu * gv(E1, jt) + vv * gv(E2, jt)          # on the face; moved off it below
        t1, t2 = basis(nt)
        r1, r2 = rng.next_float32(), rng.next_float32()
        sr = dr.sqrt(r1)
        phi = 2.0 * math.pi * r2
        d_lam = t1 * (sr * dr.cos(phi)) + t2 * (sr * dr.sin(phi)) + nt * dr.safe_sqrt(1.0 - r1)
        d_tr = dr.select(ek == SRC_BEAM, nt, d_lam)
        d = dr.normalize(dr.select(is_pt, d_pt, d_tr))
        o = dr.select(is_pt, o_pt, spawn(o_tr, nt, d))                    # off the emitting face, as Mitsuba does
        w = dr.full(mi.Float, w0, n)
        q, u, v = dr.zeros(mi.Float, n), dr.zeros(mi.Float, n), dr.zeros(mi.Float, n)
        e1 = basis(d)[0]
        active = dr.full(mi.Bool, True, n)
        bins = dr.zeros(mi.Float64, nbins)          # double: single-precision sums of equal weights drift
        if spectral:
            # the wavelength is drawn only at the first dispersive glass; until then the photon carries its source's
            # own colour (exact: the path does not depend on the wavelength before that)
            src_i = dr.gather(mi.Int32, ESRC, idx)
            row = src_i * NB
            lam = dr.full(mi.Float, -1.0, n)
            rxx = dr.gather(mi.Float, SMX, mi.UInt32(src_i))
            rzz = dr.gather(mi.Float, SMZ, mi.UInt32(src_i))
            binsX = dr.zeros(mi.Float64, nbins)
            binsZ = dr.zeros(mi.Float64, nbins)
        for depth in range(MAX_DEPTH):
            si = scene.ray_intersect(mi.Ray3f(o, d), active)
            hit = active & si.is_valid()
            active = mi.Bool(hit)
            j = mi.Int32(si.prim_index)
            p = si.p
            nn = gv(NRM, j, hit)
            cs = dr.dot(d, nn)
            k = dr.gather(mi.Int32, TGT, j, hit)
            is_t = hit & (k >= 0) & (cs < 0.0)
            kk = dr.maximum(k, 0)
            rel = p - gv(TO, kk, is_t)
            nu_k = dr.gather(mi.Int32, TNU, kk, is_t)
            nv_k = dr.gather(mi.Int32, TNV, kk, is_t)
            iu = dr.clip(mi.Int32(dr.floor(dr.dot(rel, gv(TU, kk, is_t)) / dr.gather(mi.Float, TDU, kk, is_t))), 0, nu_k - 1)
            iv = dr.clip(mi.Int32(dr.floor(dr.dot(rel, gv(TV, kk, is_t)) / dr.gather(mi.Float, TDV, kk, is_t))), 0, nv_k - 1)
            cell = dr.gather(mi.Int32, TOFF, kk, is_t) + iv * nu_k + iu
            curv = dr.gather(mi.Int32, TKIND, kk, is_t) == 1             # curved target: the triangle's patch
            cell = dr.select(curv, dr.gather(mi.Int32, TOFF, kk, is_t) + dr.gather(mi.Int32, TCELL, j, is_t), cell)
            dr.scatter_reduce(dr.ReduceOp.Add, bins, mi.Float64(w), mi.UInt32(cell), is_t)
            if spectral:
                dr.scatter_reduce(dr.ReduceOp.Add, binsX, mi.Float64(w * rxx), mi.UInt32(cell), is_t)
                dr.scatter_reduce(dr.ReduceOp.Add, binsZ, mi.Float64(w * rzz), mi.UInt32(cell), is_t)
            f = dr.select(cs < 0.0, nn, -nn)                 # normal on the side the photon came from
            kind = dr.gather(mi.Int32, KIND, j, hit)
            refl = dr.gather(mi.Float, REFL, j, hit)
            active &= kind != ABSORB
            is_m = active & (kind == MIRROR)
            is_d = active & (kind == DIFFUSE)
            is_g = active & (kind == GLASS)
            # ---- mirror: ideal conductor (Mitsuba's own Mueller matrix for a perfect conductor would be the same:
            # q kept, u and v flipped) - reflectance R
            dot_df = dr.dot(d, f)
            d_ref = d - 2.0 * dot_df * f
            # ---- glass: Mitsuba's Fresnel; cos_theta_i > 0 from the outside, eta = n_glass
            ng = dr.gather(mi.Float, NG, j, is_g)
            if spectral:                                     # dispersion: Sellmeier at the photon's wavelength
                g = dr.gather(mi.Int32, GID, j, is_g)
                disp = is_g & (g >= 0)
                need = disp & (lam < 0.0)                    # first dispersive glass: the photon's band, now
                ub = rng.next_float32()
                band = dr.binary_search(0, NB - 1,
                                        lambda i_: dr.gather(mi.Float, BC, mi.UInt32(row) + i_, need) < ub)
                bidx = mi.UInt32(row) + band
                lam = dr.select(need, dr.gather(mi.Float, BL, bidx, need), lam)
                rxx = dr.select(need, dr.gather(mi.Float, BX, bidx, need), rxx)
                rzz = dr.select(need, dr.gather(mi.Float, BZ, bidx, need), rzz)
                l2 = (lam * 1e-3) ** 2
                g6 = mi.UInt32(dr.maximum(g, 0) * 6)
                n2 = mi.Float(1.0)
                for i_ in range(3):
                    Bi = dr.gather(mi.Float, SELL, g6 + i_, disp)
                    Ci = dr.gather(mi.Float, SELL, g6 + 3 + i_, disp)
                    n2 += Bi * l2 / (l2 - Ci)
                ng = dr.select(disp, dr.sqrt(n2), ng)
            ci = dr.abs(cs)
            cos_i = dr.select(cs < 0.0, ci, -ci)              # Mitsuba: the sign says which side the light is on
            F, cos_t, _eta_it, eta_ti = mi.fresnel(cos_i, ng)
            if pol:
                # the Stokes vector from the frame e1 to the s frame of the plane of incidence (Mitsuba's rotator),
                # then Mitsuba's Mueller matrices of reflection and transmission in that frame
                s_ax = dr.cross(d, f)
                sl = dr.norm(s_ax)
                s_ax = dr.select(sl > 1e-9, s_ax / dr.maximum(sl, 1e-30), e1)
                Rm = mi.mueller.rotate_stokes_basis(d, e1, s_ax)
                q1 = Rm[1][1] * q + Rm[1][2] * u
                u1 = Rm[2][1] * q + Rm[2][2] * u
                q, u = dr.select(is_g | is_m, q1, q), dr.select(is_g | is_m, u1, u)
                MR = mi.mueller.specular_reflection(cos_i, ng)
                MT = mi.mueller.specular_transmission(cos_i, ng)
                PR = MR[0][0] + MR[0][1] * q + MR[0][2] * u + MR[0][3] * v
                PT = MT[0][0] + MT[0][1] * q + MT[0][2] * u + MT[0][3] * v
                refl_g = rng.next_float32() * (PR + PT) < PR
                qr = (MR[1][0] + MR[1][1] * q + MR[1][2] * u + MR[1][3] * v) / dr.maximum(PR, 1e-30)
                ur = (MR[2][0] + MR[2][1] * q + MR[2][2] * u + MR[2][3] * v) / dr.maximum(PR, 1e-30)
                vr = (MR[3][0] + MR[3][1] * q + MR[3][2] * u + MR[3][3] * v) / dr.maximum(PR, 1e-30)
                qt = (MT[1][0] + MT[1][1] * q + MT[1][2] * u + MT[1][3] * v) / dr.maximum(PT, 1e-30)
                ut = (MT[2][0] + MT[2][1] * q + MT[2][2] * u + MT[2][3] * v) / dr.maximum(PT, 1e-30)
                vt = (MT[3][0] + MT[3][1] * q + MT[3][2] * u + MT[3][3] * v) / dr.maximum(PT, 1e-30)
                gq = dr.select(refl_g, qr, qt)
                gu = dr.select(refl_g, ur, ut)
                gv_ = dr.select(refl_g, vr, vt)
                q = dr.select(is_g, gq, dr.select(is_m, q, q))
                u = dr.select(is_g, gu, dr.select(is_m, -u, u))
                v = dr.select(is_g, gv_, dr.select(is_m, -v, v))
                e1 = dr.select(is_g | is_m, s_ax, e1)
            else:
                refl_g = rng.next_float32() < F
            # refraction direction (eta_ti = n_incident / n_transmitted from Mitsuba; |cos_t| from Mitsuba)
            d_tra = dr.normalize(eta_ti * d + (eta_ti * ci - dr.abs(cos_t)) * f)
            go_ref = is_g & refl_g
            go_tra = is_g & ~refl_g
            # ---- diffuse: cosine-weighted about f, depolarised
            b1, b2 = basis(f)
            r1, r2 = rng.next_float32(), rng.next_float32()
            sr = dr.sqrt(r1)
            phi = 2.0 * math.pi * r2
            d_dif = b1 * (sr * dr.cos(phi)) + b2 * (sr * dr.sin(phi)) + f * dr.safe_sqrt(1.0 - r1)
            if pol:
                q = dr.select(is_d, 0.0, q)
                u = dr.select(is_d, 0.0, u)
                v = dr.select(is_d, 0.0, v)
                e1 = dr.select(is_d, basis(d_dif)[0], e1)
            w = dr.select(is_m | is_d, w * refl, w)
            d_new = dr.select(is_m | go_ref, d_ref, dr.select(is_d, d_dif, dr.select(go_tra, d_tra, d)))
            d = dr.normalize(d_new)
            o = spawn(p, nn, d)                                             # the next ray starts as Mitsuba's do
            # Russian roulette (unbiased) for weak photons after RR_DEPTH bounces
            if depth >= RR_DEPTH:
                weak = active & (w < 0.01 * w0)
                kill = weak & (rng.next_float32() < 0.5)
                active &= ~kill
                w = dr.select(weak & ~kill, 2.0 * w, w)
            # every value the next bounce reads, the random generator's state and the photon's band too: left out,
            # they stayed formulas, so each bounce's kernel replayed every earlier draw and was a new kernel to
            # compile (review 2026-12-24; closed matte room, 4 x 1e6 photons on the GPU: 64 -> 3.6 s with no kernel
            # cached, 3.2 -> 1.8 s cached, the maps bit for bit the same)
            dr.eval(o, d, w, q, u, v, e1, active, bins, rng, *((binsX, binsZ, lam, rxx, rzz) if spectral else ()))
            if depth % 4 == 3 and not dr.any(active):
                break
        bn = np.asarray(bins, float)
        bx = np.asarray(binsX, float) if spectral else None
        bz = np.asarray(binsZ, float) if spectral else None
        for k in range(K):
            nu, nv = t_nu[k], t_nv[k]
            sl = slice(t_off[k], t_off[k] + nu * nv)
            out[(k, int(b))] = bn[sl].reshape(nv, nu)
            if spectral:
                out[("X", k, int(b))] = bx[sl].reshape(nv, nu)
                out[("Z", k, int(b))] = bz[sl].reshape(nv, nu)
    return out
